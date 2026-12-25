// SPDX-License-Identifier: AGPL-3.0-or-later
//! Names a command does not have. What reads the parameters of a command skips a name it does
//! not know, so a misspelled setting (`"base_sise": 0.1`) was left out without a word, and the
//! case was not the one asked for. A command's schema has every name it takes: each name in the
//! parameters, also inside their objects and lists, is looked up there before the command runs.
//!
//! Case files are read without this check, so that a file of a newer FluidCraft still opens.

use fluidcraft::case::Kind;
use fluidcraft_case::params::closest;
use serde_json::{Map, Value};

/// Names that are read, but that the schemas do not tell of, as others took their place: the
/// sides of a domain before they were given one by one, and other words for the sides.
const OLDER: [(&str, &[&str]); 1] =
    [("#/$defs/Domain", &["minus_x", "plus_x", "minus_y", "plus_y", "minus_z", "plus_z", "upstream", "downstream", "sides", "above", "below"])];

/// How many definitions deep a form is followed: more than any has, so a definition that names
/// itself ends.
const DEEPEST: usize = 32;

/// A schema that says nothing: any value.
static ANYTHING: Value = Value::Bool(true);

/// What is wrong with the names in `given`, the parameters of a command whose schema this is,
/// in the words of a parameter error. None when the schema has them all.
pub(crate) fn unknown(schema: &Value, given: &Value) -> Option<String> {
    Schema { root: schema }.unknown(&[schema], given, "")
}

/// The same for `given` as one parameter of a command: a command that takes the same object in
/// another way asks by the one whose schema has it.
pub(crate) fn unknown_in(command: &str, parameter: &str, given: &Value) -> Option<String> {
    let schema = crate::find(command)?.input_schema();
    Schema { root: schema }.unknown(&[schema.get("properties")?.get(parameter)?], given, "")
}

/// The same for the settings of an object of the case, as `object.get` gives them.
pub(crate) fn unknown_setting(kind: Kind, object: &Value) -> Option<String> {
    // the command that adds such an object has it as a parameter
    match kind {
        Kind::Mesh => unknown_in("mesh.add", "mesh", object),
        Kind::Stop => unknown_in("stopping.add", "criterion", object),
        Kind::Report => unknown_in("report.add", "report", object),
        Kind::Monitor => unknown_in("monitor.add", "monitor", object),
        Kind::Scene => unknown_in("scene.add", "scene", object),
        Kind::FieldFunction => unknown_in("field_function.add", "function", object),
        Kind::DerivedPart => unknown_in("derived_part.add", "part", object),
        Kind::Table => unknown_in("table.add", "table", object),
        // parameter.add takes its name, expression and description one by one
        Kind::Parameter => {
            let known = ["name", "expression", "description"];
            object.as_object()?.keys().find(|k| !known.contains(&k.as_str())).map(|k| words(k, "", &known))
        }
    }
}

/// The names one object may have.
#[derive(Default)]
struct Names<'a> {
    /// Each name with what it holds, once for each form of the object that has it.
    known: Vec<(&'a str, &'a Value)>,
    /// Those of [`OLDER`].
    older: Vec<&'static str>,
    /// What any other name holds, where the object is a list of values by name.
    other: Vec<&'a Value>,
}

impl<'a> Names<'a> {
    fn add(&mut self, more: Names<'a>) {
        self.known.extend(more.known);
        self.older.extend(more.older);
        self.other.extend(more.other);
    }
}

struct Schema<'a> {
    root: &'a Value,
}

impl<'a> Schema<'a> {
    /// The definition a schema refers to (`#/$defs/…`).
    fn definition(&self, schema: &'a Value) -> Option<&'a Value> {
        let name = schema.get("$ref")?.as_str()?.strip_prefix("#/$defs/")?;
        self.root.get("$defs")?.get(name)
    }

    /// The names `object` may have by `schema`. None when the schema is not of such an object,
    /// but of a number, say, or of another `type`.
    fn names(&self, schema: &'a Value, object: &Map<String, Value>, depth: usize) -> Option<Names<'a>> {
        let mut n = Names::default();
        let is_object = |t: &Value| t == "object" || t.as_array().is_some_and(|a| a.iter().any(|t| t == "object"));
        if depth > DEEPEST || schema.get("type").is_some_and(|t| !is_object(t)) || schema.get("enum").is_some() || schema.get("const").is_some() {
            return None;
        }
        if let Some(p) = schema.get("properties").and_then(Value::as_object) {
            // its `type` (or `source`, `kind`, …) says that the object is of another form
            if p.iter().any(|(k, v)| v.get("const").zip(object.get(k)).is_some_and(|(this, given)| this != given)) {
                return None;
            }
            // a value with where it comes from may be given as the value alone
            if let (3, Some(value), true, true, None) = (p.len(), p.get("value"), p.contains_key("source"), p.contains_key("locked"), object.get("value")) {
                return self.names(value, object, depth + 1);
            }
            n.known.extend(p.iter().map(|(k, v)| (k.as_str(), v)));
        }
        if schema.get("$ref").is_some() {
            n.add(self.names(self.definition(schema)?, object, depth + 1)?);
            n.older.extend(OLDER.iter().filter(|(d, _)| schema["$ref"] == *d).flat_map(|(_, names)| *names));
        }
        let list = |key: &str| schema.get(key).and_then(Value::as_array).map(Vec::as_slice).unwrap_or_default();
        for part in list("allOf") {
            n.add(self.names(part, object, depth + 1)?);
        }
        for forms in [list("oneOf"), list("anyOf")].into_iter().filter(|f| !f.is_empty()) {
            let fit: Vec<_> = forms.iter().filter_map(|f| self.names(f, object, depth + 1)).collect();
            if fit.is_empty() {
                return None;
            }
            fit.into_iter().for_each(|f| n.add(f));
        }
        match schema.get("additionalProperties") {
            Some(Value::Bool(false)) => {}
            Some(held) => n.other.push(held),
            None if ["properties", "$ref", "allOf", "oneOf", "anyOf"].iter().all(|k| schema.get(k).is_none()) => n.other.push(&ANYTHING),
            None => {}
        }
        Some(n)
    }

    /// `schema` with what it refers to and each of its forms.
    fn forms(&self, schema: &'a Value, out: &mut Vec<&'a Value>) {
        if out.iter().any(|seen| std::ptr::eq(*seen, schema)) {
            return;
        }
        out.push(schema);
        let parts = ["allOf", "oneOf", "anyOf"].into_iter().filter_map(|k| schema.get(k)?.as_array()).flatten();
        for part in self.definition(schema).into_iter().chain(parts) {
            self.forms(part, out);
        }
    }

    /// The first name in `given` that no schema of `schemas` has there, and what is wrong with
    /// it; `at` is where `given` stands in the parameters (`mesh.controls`).
    fn unknown(&self, schemas: &[&'a Value], given: &Value, at: &str) -> Option<String> {
        let inside = |k: &str| if at.is_empty() { k.to_string() } else { format!("{at}.{k}") };
        match given {
            Value::Object(object) => {
                let n = schemas.iter().filter_map(|s| self.names(s, object, 0)).reduce(|mut a, b| {
                    a.add(b);
                    a
                })?;
                object.iter().find_map(|(name, value)| {
                    let mut holds: Vec<&Value> = n.known.iter().filter(|(k, _)| k == name).map(|(_, s)| *s).collect();
                    if holds.is_empty() {
                        if n.older.contains(&name.as_str()) {
                            return None;
                        }
                        if n.other.is_empty() {
                            return Some(words(name, at, &n.known.iter().map(|(k, _)| *k).collect::<Vec<_>>()));
                        }
                        holds.clone_from(&n.other);
                    }
                    self.unknown(&holds, value, &inside(name))
                })
            }
            Value::Array(list) => {
                let mut forms = vec![];
                schemas.iter().for_each(|s| self.forms(s, &mut forms));
                list.iter().enumerate().find_map(|(i, value)| {
                    let holds: Vec<&Value> = forms.iter().filter_map(|f| f.get("prefixItems").and_then(|p| p.get(i)).or_else(|| f.get("items"))).collect();
                    self.unknown(&holds, value, &inside(&i.to_string()))
                })
            }
            _ => None,
        }
    }
}

/// The error in the words the parameters' reader has for it, with the name that may have been
/// meant.
fn words(name: &str, at: &str, known: &[&str]) -> String {
    let mut known = known.to_vec();
    known.sort_unstable();
    known.dedup();
    let place = if at.is_empty() { String::new() } else { format!(" in `{at}`") };
    let near = closest(name, known.iter().copied()).map(|k| format!(" (did you mean `{k}`?)")).unwrap_or_default();
    let list = known.iter().map(|k| format!("`{k}`")).collect::<Vec<_>>().join(", ");
    let expected = match known.len() {
        0 => "there are no fields".into(),
        1 => format!("expected {list}"),
        _ => format!("expected one of {list}"),
    };
    format!("unknown field `{name}`{place}{near}, {expected}")
}

#[cfg(test)]
mod tests {
    use super::*;
    use serde_json::json;

    /// What the check says of command `id` with these parameters.
    fn says(id: &str, given: Value) -> Option<String> {
        unknown(crate::find(id).unwrap().input_schema(), &given)
    }

    #[test]
    fn a_name_is_looked_up_where_it_stands() {
        assert_eq!(says("case.set", json!({"speed": 12.0})), None);
        let e = says("case.set", json!({"spead": 12.0})).unwrap();
        assert!(e.starts_with("unknown field `spead` (did you mean `speed`?), expected one of `angle_of_attack`, `cells`, "), "{e}");
        assert_eq!(says("session.info", json!({"all": true})).unwrap(), "unknown field `all`, there are no fields");
        // inside an object, and inside one of a list
        let mesh = |controls: Value| json!({"mesh": {"name": "M", "type": "polyhedral", "source": "automated", "base_size": 0.1, "controls": controls}});
        assert_eq!(says("mesh.add", mesh(json!({"no_prism_layers": true}))), None);
        let e = says("mesh.add", mesh(json!({"no_prism_layer": true}))).unwrap();
        assert!(e.starts_with("unknown field `no_prism_layer` in `mesh.controls` (did you mean `no_prism_layers`?), expected one of "), "{e}");
        let batch = json!({"commands": [{"command": "case.set", "params": {"spead": 1.0}}, {"command": "case.set", "parameters": {}}]});
        // what a step's own command takes is that command's to say
        assert_eq!(says("case.batch", batch).unwrap(), "unknown field `parameters` in `commands.1`, expected one of `command`, `params`");
    }

    #[test]
    fn the_names_are_those_of_the_objects_own_type() {
        let kind = |kind: Value| says("boundary.set", json!({"region": "R", "name": "Front", "kind": kind}));
        assert_eq!(kind(json!({"type": "inlet", "speed": 3.0})), None);
        let e = kind(json!({"type": "inlet", "speed": 3.0, "pressure": 0.0})).unwrap();
        assert_eq!(e, "unknown field `pressure` in `kind`, expected one of `direction`, `given`, `speed`, `type`");
        assert_eq!(kind(json!({"type": "outlet", "pressure": 0.0})), None);
        // a type there is not, a value of another kind and a name that is missing are for what
        // reads the parameters to say
        assert_eq!(kind(json!({"type": "inlett", "speeed": 3.0})), None);
        assert_eq!(kind(json!("inlet")), None);
        assert_eq!(says("boundary.set", json!({"region": {"name": "R"}})), None);
    }

    #[test]
    fn names_that_are_read_though_no_schema_tells_of_them() {
        let domain = |d: Value| says("region.set", json!({"name": "R", "domain": d}));
        assert_eq!(domain(json!({"x_min": 1.0, "x_max": 3.0, "y_min": 1.0, "y_max": 1.0, "z_min": 1.0, "z_max": 1.0})), None);
        assert_eq!(domain(json!({"upstream": 1.0, "downstream": 3.0, "sides": 1.0, "above": 1.0, "below": 1.0})), None);
        let e = domain(json!({"upstrem": 1.0})).unwrap();
        assert!(e.contains("`x_min`") && !e.contains("`upstream`"), "{e}");
        // a value with where it comes from, and the value alone
        let solid = |properties: Value| says("solid.add", json!({"solid": {"name": "S", "properties": properties}}));
        let steel = json!({"density": 7850.0, "conductivity": 45.0, "specific_heat": 490.0});
        assert_eq!(solid(json!({"value": steel, "source": {"kind": "user"}, "locked": true})), None);
        assert_eq!(solid(steel), None);
        assert!(solid(json!({"density": 7850.0, "conductivty": 45.0})).unwrap().starts_with("unknown field `conductivty` in `solid.properties` (did you mean `conductivity`?)"));
        assert!(solid(json!({"value": {"densty": 7850.0}})).unwrap().starts_with("unknown field `densty` in `solid.properties.value`"));
    }

    #[test]
    fn the_settings_of_an_object_of_the_case() {
        assert_eq!(unknown_setting(Kind::Mesh, &json!({"name": "M", "type": "lattice", "cells": 32})), None);
        let e = unknown_setting(Kind::Mesh, &json!({"name": "M", "type": "lattice", "cels": 32})).unwrap();
        assert_eq!(e, "unknown field `cels` (did you mean `cells`?), expected one of `cells`, `generated`, `name`, `type`");
        assert!(unknown_setting(Kind::Parameter, &json!({"name": "U", "value": "12 m/s"})).unwrap().contains("`expression`"));
    }
}
