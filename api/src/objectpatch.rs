// SPDX-License-Identifier: AGPL-3.0-or-later
//! `object.patch`: change one setting of a case object by its place in the JSON `object.get`
//! gives, checked by the same code as `object.set`. It is the command every field of Studio's
//! property panels runs when it is let go (Enter, Tab, focus lost, drag released), so one edit is
//! one journal line and one undo step with a readable label, and an agent can do the same.
//!
//! A value may be a number, a word, a list, or, where the setting is a number whose unit is known,
//! a quantity with a unit ("2 min", "12 mm") or an expression of parameters (`${U_inf} * 2`),
//! which makes the number follow it (`value.bind`). A setting is named by its JSON pointer
//! ("/shape/radius") or as `value.set` names it ("shape.radius").
//!
//! [`commands_for`] works the other way round: from a case as a panel edited it to the commands
//! that make the same change.

use crate::commands::{bad, ApiError, ObjectRef, ObjectSet, Output};
use crate::session::Session;
use fluidcraft::case::{Case, Kind};
use fluidcraft_case::params::{field_dim, fits, Values};
use fluidcraft_case::units::Quantity;
use schemars::JsonSchema;
use serde::{Deserialize, Deserializer, Serialize};
use serde_json::{json, Value};

/// One setting of an object and its new value.
#[derive(Deserialize, Serialize, JsonSchema, Clone, Debug, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct Change {
    /// The setting's place in the object as object.get gives it: "/passes" (or "passes"), "/displayers/0/opacity".
    pub path: String,
    /// The new value: a number in SI units, a text, a list, true or false, or null for the setting's
    /// default, as an object has it that was made without it; or, for a number whose unit is known, a
    /// text with a unit ("2 min") or an expression of parameters ("${U_inf} * 2").
    pub value: Value,
}

/// A value that is given, null too: only one that is left out is None.
fn given<'de, D: Deserializer<'de>>(d: D) -> Result<Option<Value>, D::Error> {
    Value::deserialize(d).map(Some)
}

/// How the schema describes `changes`; [`several`] reads them.
#[derive(JsonSchema)]
#[serde(untagged)]
#[allow(dead_code)]
enum Several {
    List(Vec<Change>),
    /// The settings' names and their new values: {"base_size": 0.1, "/controls/growth": 1.2}.
    Map(serde_json::Map<String, Value>),
}

/// Several changes: a list of {path, value}, or a map of names and values.
fn several<'de, D: Deserializer<'de>>(d: D) -> Result<Option<Vec<Change>>, D::Error> {
    match Value::deserialize(d)? {
        Value::Null => Ok(None),
        // one change that was not put into a list
        Value::Object(m) if m.len() == 2 && m.get("path").is_some_and(Value::is_string) && m.contains_key("value") => several(json!([m])).map_err(serde::de::Error::custom),
        Value::Object(m) => Ok(Some(m.into_iter().map(|(path, value)| Change { path, value }).collect())),
        list => serde_json::from_value(list).map(Some).map_err(serde::de::Error::custom),
    }
}

#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct ObjectPatch {
    pub kind: Kind,
    /// The object's name, as case.get lists it.
    pub name: String,
    /// One setting's place in the object as object.get gives it: "/passes" (or "passes"), "/kind/cells".
    #[serde(default)]
    pub path: Option<String>,
    /// Its new value (see `changes`); null for its default.
    #[serde(default, deserialize_with = "given")]
    #[schemars(with = "Option<Value>")]
    pub value: Option<Value>,
    /// Several settings of the object at once, as one step: a list of {"path": …, "value": …}, or a map
    /// of the settings' names and their values.
    #[serde(default, deserialize_with = "several")]
    #[schemars(with = "Option<Several>")]
    pub changes: Option<Vec<Change>>,
}

/// The folder a kind of object has in node paths (the nodes numbers can follow parameters at).
fn folder(k: Kind) -> Option<&'static str> {
    Some(match k {
        Kind::Mesh => "meshes",
        Kind::Stop => "stopping",
        Kind::Report => "reports",
        Kind::Monitor => "plots",
        Kind::Scene => "scenes",
        Kind::DerivedPart => "derived_parts",
        Kind::FieldFunction | Kind::Parameter | Kind::Table => return None,
    })
}

/// The dotted field name of a pointer ("/shape/origin/2" is "shape.origin.2").
fn field_of(path: &str) -> String {
    path.trim_start_matches('/').split('/').map(|t| t.replace("~1", "/").replace("~0", "~")).collect::<Vec<_>>().join(".")
}

/// The JSON pointer of the setting of `obj` that `path` names: a pointer already, or the name
/// `value.set` has for it ("shape.radius").
fn pointer(obj: &Value, path: &str) -> Result<String, ApiError> {
    let path = path.trim();
    let p = match path.strip_prefix('/') {
        Some(_) => path.to_string(),
        // a name that has a dot or a slash itself
        None if obj.get(path).is_some() => format!("/{}", path.replace('~', "~0").replace('/', "~1")),
        None => format!("/{}", path.replace('.', "/")),
    };
    match p.as_str() {
        "/" => Err(bad(format!("object.patch: \"{path}\" names no setting; \"/passes\" and \"passes\" do (object.get shows the object)"))),
        "/name" => Err(bad("object.patch does not rename: use object.rename")),
        _ => Ok(p),
    }
}

/// Set `v` at `path` of `obj`: an existing setting, or one that is not there. An optional setting
/// is left out of an object, and so is a group of settings that are all at their defaults: it is
/// made on the way ([`crate::names`] tells the ones that are no setting at all).
fn put(obj: &mut Value, path: &str, v: Value) -> Result<(), ApiError> {
    let (parent, key) = path.rsplit_once('/').unwrap_or(("", path));
    let word = |t: &str| t.replace("~1", "/").replace("~0", "~");
    let mut at = obj;
    let mut way = String::new();
    for t in parent.split('/').skip(1) {
        let on = match at {
            Value::Object(m) => {
                let group = m.entry(word(t)).or_insert(Value::Null);
                if group.is_null() {
                    *group = json!({});
                }
                Some(group)
            }
            Value::Array(list) => t.parse().ok().and_then(|i: usize| list.get_mut(i)),
            _ => return Err(bad(format!("object.patch: nothing at \"{path}\": \"{way}\" is not an object with settings"))),
        };
        way = format!("{way}/{t}");
        at = on.ok_or_else(|| bad(format!("object.patch: nothing at \"{path}\": there is no \"{way}\" in the object (object.get shows its settings)")))?;
    }
    match at {
        Value::Object(m) => {
            m.insert(word(key), v);
            Ok(())
        }
        Value::Array(list) => {
            let n = list.len();
            let slot = key.parse().ok().and_then(|i: usize| list.get_mut(i));
            *slot.ok_or_else(|| bad(format!("object.patch: nothing at \"{path}\": \"{way}\" is a list of {n}")))? = v;
            Ok(())
        }
        _ => Err(bad(format!("object.patch: nothing at \"{path}\": \"{way}\" is not an object with settings"))),
    }
}

/// Leave the setting at `path` out of `obj`, which is its default.
fn leave_out(obj: &mut Value, path: &str) {
    let (parent, key) = path.rsplit_once('/').unwrap_or(("", path));
    if let Some(Value::Object(m)) = obj.pointer_mut(parent) {
        m.remove(&key.replace("~1", "/").replace("~0", "~"));
    }
}

/// An expression to bind to a field of an object: its node, the field and the expression.
type Bound = (String, String, String);

/// Apply object.patch's `changes` to the object's JSON, with the case's parameters `values`; returns
/// the expressions to bind afterwards and whether the object is another one.
fn apply_changes(kind: Kind, name: &str, obj: &mut Value, changes: &[Change], values: &Values) -> Result<(Vec<Bound>, bool), ApiError> {
    let mut binds = vec![];
    let mut set = false;
    for c in changes {
        let field = field_of(&c.path);
        let node = folder(kind).map(|f| format!("{f}/{name}"));
        let dim = node.as_deref().and_then(|n| field_dim(n, &field));
        // a number, or a setting left out at its default that is known to be one
        let there = obj.pointer(&c.path).filter(|v| !v.is_null());
        let (is_there, number) = (there.is_some(), there.map_or(dim.is_some(), Value::is_number));
        let value = match &c.value {
            Value::String(text) if number => {
                let t = text.trim();
                // a number that follows an expression of parameters
                if !fluidcraft_case::params::references(t).is_empty() {
                    let Some(node) = &node else {
                        return Err(bad(format!("object.patch: {field} cannot follow an expression: only numbers of meshes, stopping criteria, reports, plots, scenes and derived parts can")));
                    };
                    binds.push((node.clone(), field.clone(), t.to_string()));
                    // (one that is not in the object goes in first, as it can only then follow)
                    if !is_there {
                        let q = values.eval(t).map_err(|e| bad(format!("object.patch: {field} of {name} = {t}: {e}")))?;
                        fits(q, dim).map_err(|e| bad(format!("object.patch: {field} of {name} = {t}: {e}")))?;
                        put(obj, &c.path, json!(q.si))?;
                        set = true;
                    }
                    continue;
                }
                let si = match dim {
                    Some(d) => Quantity::parse_as(t, d).map_err(|e| bad(format!("object.patch: {field} of {name}: {e}")))?,
                    None => t.parse::<f64>().map_err(|_| bad(format!("object.patch: {field} of {name} is a number in SI units; \"{t}\" has a unit that cannot be checked here (give the number, or bind an expression of parameters)")))?,
                };
                json!(si)
            }
            v => v.clone(),
        };
        // a whole-number setting takes a whole number
        let value = match (&value, obj.pointer(&c.path)) {
            (Value::Number(n), Some(old)) if old.is_u64() && !n.is_u64() && !n.is_i64() => json!(n.as_f64().unwrap_or(0.0).round().max(0.0) as u64),
            (Value::Number(n), Some(old)) if old.is_i64() && !n.is_u64() && !n.is_i64() => json!(n.as_f64().unwrap_or(0.0).round() as i64),
            _ => value,
        };
        put(obj, &c.path, value)?;
        set = true;
    }
    Ok((binds, set))
}

fn changes_of(p: &ObjectPatch) -> Result<Vec<Change>, ApiError> {
    match (&p.path, &p.value, &p.changes) {
        (Some(path), Some(value), None) => Ok(vec![Change { path: path.clone(), value: value.clone() }]),
        (Some(path), None, None) => Err(bad(format!("object.patch: give the new `value` of \"{path}\" (null for its default)"))),
        (None, None, Some(list)) if !list.is_empty() => Ok(list.clone()),
        _ => Err(bad("object.patch: give `path` and `value` (one setting), or `changes` (several settings of the object: a list of {path, value}, or a map of names and values)")),
    }
}

pub(crate) fn object_patch(s: &mut Session, p: ObjectPatch) -> Result<Output, ApiError> {
    let mut changes = changes_of(&p)?;
    // a run takes stopping criteria, reports, plots, scenes, derived parts, field functions and
    // tables as it goes; the rest waits for the next run
    if s.running() && matches!(p.kind, Kind::Mesh | Kind::Parameter) {
        return Err(crate::commands::state_error(format!(
            "a run is going: a {} cannot change until it stops (stopping criteria, reports, plots, scenes, derived parts, field functions and tables can)",
            fluidcraft::case::kind_word(p.kind)
        )));
    }
    let mut obj = crate::commands::object_get(s, ObjectRef { kind: p.kind, name: p.name.clone() })?.json["object"].clone();
    for c in &mut changes {
        c.path = pointer(&obj, &c.path)?;
    }
    let (binds, set) = apply_changes(p.kind, &p.name, &mut obj, &changes, &s.case.parameter_values())?;
    // all or nothing: a refused change leaves the case as it was
    let saved = s.case.clone();
    let r = (|| {
        if set {
            // a setting its kind does not have is a misspelt one. One that is not in the object as
            // object.get gives it may still be a setting: one at its default is left out there
            if let Some(e) = crate::names::unknown_setting(p.kind, &obj) {
                return Err(bad(format!("object.patch: not a setting of this {}: {e}", fluidcraft::case::kind_word(p.kind))));
            }
            // a switch, a list or a number has no null: one that goes back to its default is left out, as object.get
            // leaves it out. (The mesh that was made for a mesh object stays when it is left out, and goes with a null)
            for c in changes.iter().filter(|c| c.value.is_null() && !(p.kind == Kind::Mesh && c.path == "/generated")) {
                leave_out(&mut obj, &c.path);
            }
            crate::commands::object_set(s, ObjectSet { kind: p.kind, name: p.name.clone(), object: obj })?;
        }
        for (node, field, expression) in binds {
            crate::parameters::value_bind(s, crate::parameters::ValueBind { node, field, expression })?;
        }
        s.push_criteria();
        let mut out = crate::commands::object_get(s, ObjectRef { kind: p.kind, name: p.name.clone() })?.json;
        out["issues"] = crate::commands::issues(s);
        Ok(out)
    })();
    match r {
        Ok(out) => Ok(out.into()),
        Err(e) => {
            s.case = saved;
            Err(e)
        }
    }
}

// ---------------------------------------------------------------- from a changed case to commands

/// The pointers where `b` differs from `a` (an object's settings, one pointer for each setting
/// that differs; a list that differs is one setting), with the new value (null where `b` has
/// none: the setting is at its default).
pub fn json_diff(a: &Value, b: &Value) -> Vec<Change> {
    fn esc(k: &str) -> String {
        k.replace('~', "~0").replace('/', "~1")
    }
    fn go(a: &Value, b: &Value, at: &str, out: &mut Vec<Change>) {
        match (a, b) {
            (Value::Object(x), Value::Object(y)) => {
                let mut keys: Vec<&String> = x.keys().chain(y.keys()).collect();
                keys.sort();
                keys.dedup();
                for k in keys {
                    let p = format!("{at}/{}", esc(k));
                    match (x.get(k), y.get(k)) {
                        (Some(l), Some(r)) => go(l, r, &p, out),
                        (None, Some(r)) => out.push(Change { path: p, value: r.clone() }),
                        (Some(_), None) => out.push(Change { path: p, value: Value::Null }),
                        (None, None) => {}
                    }
                }
            }
            _ if a == b => {}
            _ => out.push(Change { path: at.to_string(), value: b.clone() }),
        }
    }
    let mut out = vec![];
    go(a, b, "", &mut out);
    out
}

/// What [`commands_for`] makes of a case a panel changed.
#[derive(Debug, PartialEq)]
pub struct Commands {
    /// The commands that make the change (command id, parameters), in order.
    pub commands: Vec<(String, Value)>,
    /// True when `after` differs from `before` in something no command is made for.
    pub unmapped: bool,
}

fn object_changes<T: serde::Serialize + fluidcraft::case::Named + Clone>(kind: Kind, a: &fluidcraft::case::ObjectList<T>, b: &fluidcraft::case::ObjectList<T>, out: &mut Commands) {
    let same_names = a.len() == b.len() && a.iter().zip(b.iter()).all(|(x, y)| x.name() == y.name());
    if !same_names {
        out.unmapped = true;
        return;
    }
    for (x, y) in a.iter().zip(b.iter()) {
        let (jx, jy) = (serde_json::to_value(x).unwrap_or_default(), serde_json::to_value(y).unwrap_or_default());
        if jx == jy {
            continue;
        }
        let mut changes = json_diff(&jx, &jy);
        match changes.len() {
            0 => {}
            1 => {
                let c = changes.remove(0);
                out.commands.push(("object.patch".into(), json!({"kind": kind, "name": x.name(), "path": c.path, "value": c.value})));
            }
            _ => out.commands.push(("object.patch".into(), json!({"kind": kind, "name": x.name(), "changes": changes}))),
        }
    }
}

/// The commands that turn `before` into `after`, a case a panel edited in place: `object.patch`
/// for the objects of the case's folders (meshes, stopping criteria, reports, plots, tables,
/// scenes, field functions, derived parts) and `case.set` for the wind tunnel's refinement and
/// units. `unmapped` when something else differs, or objects were added, removed or renamed
/// (those have commands of their own).
pub fn commands_for(before: &Case, after: &Case) -> Commands {
    let mut out = Commands { commands: vec![], unmapped: false };
    object_changes(Kind::Mesh, &before.meshes, &after.meshes, &mut out);
    object_changes(Kind::Stop, &before.stopping, &after.stopping, &mut out);
    object_changes(Kind::Report, &before.reports, &after.reports, &mut out);
    object_changes(Kind::Monitor, &before.monitors, &after.monitors, &mut out);
    object_changes(Kind::Table, &before.tables, &after.tables, &mut out);
    object_changes(Kind::Scene, &before.scenes, &after.scenes, &mut out);
    object_changes(Kind::FieldFunction, &before.field_functions, &after.field_functions, &mut out);
    object_changes(Kind::DerivedPart, &before.derived_parts, &after.derived_parts, &mut out);
    // the rest of the case, with what is mapped made equal: anything left differs unmapped
    let mut rest = after.clone();
    rest.meshes = before.meshes.clone();
    rest.stopping = before.stopping.clone();
    rest.reports = before.reports.clone();
    rest.monitors = before.monitors.clone();
    rest.tables = before.tables.clone();
    rest.scenes = before.scenes.clone();
    rest.field_functions = before.field_functions.clone();
    rest.derived_parts = before.derived_parts.clone();
    // the units shown are a preference of the person, not an edit (units.set is not journaled)
    rest.units = before.units.clone();
    if rest.tunnel.refinement != before.tunnel.refinement {
        out.commands.push(("case.set".into(), json!({"refinement": rest.tunnel.refinement})));
        rest.tunnel.refinement = before.tunnel.refinement.clone();
    }
    if rest.tunnel.scale != before.tunnel.scale {
        out.commands.push(("case.set".into(), json!({"scale": rest.tunnel.scale})));
        rest.tunnel.scale = before.tunnel.scale;
    }
    if rest != *before {
        out.unmapped = true;
    }
    out
}
