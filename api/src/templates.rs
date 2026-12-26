// SPDX-License-Identifier: AGPL-3.0-or-later
//! The case templates as forms, for `template.list`: each template's inputs with a plain label,
//! the unit to show them in, a default and a line of help, so a front end can ask for them
//! (Studio's New case dialog) and an agent knows what each input means.
//!
//! The inputs come from the templates' JSON Schema, so a new input shows up here without new
//! code; the table below only adds the words, the units, the defaults and the order.
//!
//! Values (`default`, the `value` of a choice) are in SI units. `unit` is the unit to show and
//! type a value in; a front end converts with `fluidcraft_case::units` (a ramp angle is stored
//! in radians and shown in degrees).

use serde_json::{json, Map, Value};

/// One form per template, in the order of `list` (id, description):
/// `{template, title, purpose, description, inputs: [{name, label, kind, unit, default,
/// required, help, choices?, empty?, files?}]}`. `kind` is `file`, `number`, `vector` (three
/// numbers), `choice`, `bool` or `text`; `empty` says what leaving an optional input empty means,
/// `files` which file types a `file` may be (their extensions).
pub fn forms(list: &[(&str, &str)], schema: &Value) -> Vec<Value> {
    list.iter()
        .map(|(id, what)| {
            let inputs: Vec<Value> = fields(schema, id).into_iter().map(|(name, prop, required)| input(id, &name, &prop, required)).collect();
            json!({"template": id, "title": title(id), "purpose": purpose(what), "description": what, "inputs": inputs})
        })
        .collect()
}

/// The template's name as the user sees it.
pub fn title(id: &str) -> String {
    match id {
        "wind_tunnel" => fluidcraft_case::setup::templates::WIND_TUNNEL.into(),
        "internal_flow" => "Flow inside a part".into(),
        "wind_comfort" => "Wind comfort round buildings".into(),
        "free_fall_lifeboat" => fluidcraft_case::setup::templates::FREE_FALL_LIFEBOAT.into(),
        _ => sentence(id),
    }
}

/// `hull_length` → "Hull length".
fn sentence(name: &str) -> String {
    let s = name.replace('_', " ");
    let mut c = s.chars();
    c.next().map(|f| f.to_uppercase().collect::<String>() + c.as_str()).unwrap_or_default()
}

/// The first sentence of a description: what the template is for, in one line.
fn purpose(what: &str) -> String {
    match what.find(". ") {
        Some(i) => what[..=i].to_string(),
        None => what.to_string(),
    }
}

/// The inputs of template `id` in the schema: (name, property schema, required), in the
/// table's order, then any the table does not know (alphabetical).
fn fields(schema: &Value, id: &str) -> Vec<(String, Value, bool)> {
    let defs = schema.get("$defs").cloned().unwrap_or(Value::Null);
    let variants = schema.get("oneOf").and_then(Value::as_array).cloned().unwrap_or_default();
    let Some(v) = variants.iter().find(|v| tag_of(v) == Some(id)) else { return vec![] };
    let mut props = Map::new();
    let mut required: Vec<String> = vec![];
    collect(v, &defs, &mut props, &mut required, 0);
    props.remove("template");
    let mut names: Vec<String> = order(id).iter().map(|s| s.to_string()).filter(|n| props.contains_key(n)).collect();
    names.extend(props.keys().filter(|k| !order(id).contains(&k.as_str())).cloned());
    names.into_iter().map(|n| (n.clone(), props[&n].clone(), required.contains(&n))).collect()
}

fn tag_of(v: &Value) -> Option<&str> {
    let t = v.pointer("/properties/template")?;
    t.get("const").and_then(Value::as_str).or_else(|| t.pointer("/enum/0").and_then(Value::as_str))
}

/// Gather the properties of a variant, following `$ref` and `allOf` into the definitions.
fn collect(v: &Value, defs: &Value, props: &mut Map<String, Value>, required: &mut Vec<String>, depth: usize) {
    if depth > 4 {
        return;
    }
    if let Some(p) = v.get("properties").and_then(Value::as_object) {
        for (k, x) in p {
            props.insert(k.clone(), x.clone());
        }
    }
    for r in v.get("required").and_then(Value::as_array).into_iter().flatten().filter_map(Value::as_str) {
        required.push(r.to_string());
    }
    if let Some(d) = v.get("$ref").and_then(Value::as_str).and_then(|r| r.strip_prefix("#/$defs/")).and_then(|n| defs.get(n)) {
        collect(d, defs, props, required, depth + 1);
    }
    for a in v.get("allOf").and_then(Value::as_array).into_iter().flatten() {
        collect(a, defs, props, required, depth + 1);
    }
}

/// How to ask for a property, from its schema: (kind, may be left empty).
fn kind_of(p: &Value) -> (&'static str, bool) {
    let types: Vec<&str> = match p.get("type") {
        Some(Value::String(s)) => vec![s.as_str()],
        Some(Value::Array(a)) => a.iter().filter_map(Value::as_str).collect(),
        _ => vec![],
    };
    let nullable = types.contains(&"null");
    let kind = if types.contains(&"number") || types.contains(&"integer") {
        "number"
    } else if types.contains(&"array") {
        let three = p.get("minItems").and_then(Value::as_u64) == Some(3) && p.get("maxItems").and_then(Value::as_u64) == Some(3);
        if three {
            "vector"
        } else {
            "text"
        }
    } else if types.contains(&"boolean") {
        "bool"
    } else {
        "text"
    };
    (kind, nullable)
}

fn input(template: &str, name: &str, prop: &Value, required: bool) -> Value {
    let (kind, nullable) = kind_of(prop);
    let mut i = json!({
        "name": name,
        "label": sentence(name),
        "kind": kind,
        "unit": "",
        "default": prop.get("default").cloned().unwrap_or(Value::Null),
        "required": required && !nullable,
        "help": prop.get("description").and_then(Value::as_str).unwrap_or(""),
    });
    if let Value::Object(extra) = look(template, name) {
        for (k, v) in extra {
            i[k] = v;
        }
    }
    i
}

/// The order inputs are asked in.
fn order(template: &str) -> &'static [&'static str] {
    match template {
        "wind_tunnel" => &["part", "scale", "speed", "fluid", "ground"],
        "internal_flow" => &["part", "scale", "speed", "fluid"],
        "wind_comfort" => &["buildings", "scale", "land", "level", "weather"],
        "free_fall_lifeboat" => &["hull", "scale", "hull_length", "mass", "cg", "inertia", "drop_height", "ramp_angle", "slide_length", "water"],
        _ => &[],
    }
}

/// File units as a choice of scale factors.
fn units(guess: bool) -> Value {
    let mut v = vec![];
    if guess {
        v.push(json!({"label": "guess from the part's size", "value": null}));
    }
    // the units of the part's own panel, in its order
    v.extend([("m", 1.0), ("mm", 1e-3), ("cm", 1e-2), ("µm", 1e-6), ("in", 0.0254), ("ft", 0.3048)].map(|(l, s)| json!({"label": l, "value": s})));
    Value::Array(v)
}

/// Words, units, defaults and choices for the known inputs.
fn look(template: &str, name: &str) -> Value {
    match (template, name) {
        ("wind_tunnel", "part") => json!({"label": "Part", "kind": "file", "files": ["stl", "3mf", "step", "stp"], "empty": "import the part later"}),
        ("internal_flow", "part") => json!({
            "label": "Part",
            "kind": "file",
            "files": ["stl", "3mf", "step", "stp"],
            "help": "The pipe, duct, valve or tank as it is drawn, walls and all: each of its openings gets a lid. The fluid itself, as a closed part, will do too."
        }),
        ("wind_tunnel" | "internal_flow", "scale") => json!({"label": "Units", "kind": "choice", "choices": units(true), "default": null}),
        ("wind_tunnel", "speed") => json!({"label": "Velocity", "unit": "m/s", "default": 10.0}),
        ("wind_tunnel", "fluid") => {
            let choices = ["Air", "Water", "Sea water"].map(|m| json!({"label": m, "value": m}));
            json!({"label": "Fluid", "kind": "choice", "choices": choices, "default": "Air", "help": "A material of the library: its density and viscosity are the tunnel's fluid."})
        }
        ("internal_flow", "speed") => json!({
            "label": "Velocity",
            "unit": "m/s",
            "default": fluidcraft::model::InternalFlow::SPEED,
            "help": "How fast the fluid comes in at the inlet: the first opening from low to high x. To make another opening the inlet, change its Type once the case is made."
        }),
        ("internal_flow", "fluid") => {
            let choices = ["Water", "Sea water", "Air"].map(|m| json!({"label": m, "value": m}));
            json!({"label": "Fluid", "kind": "choice", "choices": choices, "default": fluidcraft::model::InternalFlow::FLUID, "help": "A material of the library: its density and viscosity are those of the flow."})
        }
        ("wind_tunnel", "ground") => json!({
            "label": "Ground at the part's lowest point",
            "kind": "bool",
            "default": false,
            "help": "On: the part stands on the ground (a car on the road, a building) and the floor of the tunnel touches its lowest point. Off: the part floats in the middle of the tunnel, as a ball or a wing does."
        }),
        ("wind_comfort", "buildings") => json!({
            "label": "Buildings",
            "kind": "file",
            "files": ["json", "geojson", "stl", "3mf", "step", "stp"],
            "help": "The buildings at full size, those round the place too. A map: an OpenStreetMap reply from the Overpass API (out geom), or GeoJSON. Or a model of them with z up and y to the north; Wind comfort can say another way later."
        }),
        ("wind_comfort", "scale") => json!({"label": "Units", "kind": "choice", "choices": units(false), "default": 1.0, "help": "The length unit an STL file was written in. The other files carry their own."}),
        ("wind_comfort", "land") => {
            use fluidcraft_case::wind::Land;
            let choices = Land::ALL.map(|l| json!({"label": l.label(), "value": l}));
            json!({"label": "Land round them", "kind": "choice", "choices": choices, "default": Land::default(), "help": "What the wind comes in over before it reaches the buildings: the rougher the land, the slower the wind near the ground."})
        }
        ("wind_comfort", "level") => {
            use fluidcraft::preflight::Level;
            let choices = Level::ALL.map(|l| json!({"label": l.label(), "value": l}));
            json!({"label": "Fidelity", "kind": "choice", "choices": choices, "default": Level::Draft, "help": "How fine the cells are where people walk, and how long each direction runs. Draft is a first look; the case can be made finer later."})
        }
        ("wind_comfort", "weather") => json!({"label": "Weather file", "kind": "file", "files": ["csv", "txt"], "empty": "read it later"}),
        ("free_fall_lifeboat", "hull") => {
            json!({"label": "Hull file", "kind": "file", "files": ["stl"], "help": "The hull geometry (an STL file), in the boat's own coordinates."})
        }
        ("free_fall_lifeboat", "scale") => {
            json!({"label": "Units", "kind": "choice", "choices": units(false), "default": 1.0, "help": "The length unit the hull file was written in."})
        }
        ("free_fall_lifeboat", "hull_length") => json!({"label": "Hull length", "unit": "m", "empty": "read from the hull file"}),
        ("free_fall_lifeboat", "mass") => json!({"label": "Mass", "unit": "kg", "default": 14000.0, "help": "Loaded mass of the boat with people and equipment."}),
        ("free_fall_lifeboat", "cg") => {
            json!({"label": "Centre of gravity", "unit": "m", "default": [4.0, 0.0, 1.2], "help": "Where the mass is centred, in the hull file's coordinates (x forward, z up)."})
        }
        ("free_fall_lifeboat", "inertia") => {
            json!({"label": "Moments of inertia", "unit": "kg·m²", "default": [2e4, 1e5, 1e5], "help": "About the centre of gravity: roll, pitch and yaw."})
        }
        ("free_fall_lifeboat", "drop_height") => json!({"label": "Drop height", "unit": "m", "default": 32.0}),
        ("free_fall_lifeboat", "ramp_angle") => json!({"label": "Ramp angle", "unit": "°", "default": 35f64.to_radians()}),
        ("free_fall_lifeboat", "slide_length") => json!({"label": "Slide length", "unit": "m", "default": 6.0}),
        ("free_fall_lifeboat", "water") => {
            json!({"label": "Water", "kind": "choice", "choices": [{"label": "Sea water", "value": "Sea water"}, {"label": "Fresh water", "value": "Water"}], "default": "Sea water"})
        }
        _ => Value::Null,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn all() -> Vec<Value> {
        let schema = serde_json::to_value(schemars::schema_for!(fluidcraft::model::TemplateInputs)).unwrap();
        forms(&fluidcraft::model::template_list(), &schema)
    }

    #[test]
    fn every_template_is_a_form_with_labels_units_and_defaults() {
        let f = all();
        assert_eq!(f.len(), fluidcraft::model::template_list().len());
        let boat = f.iter().find(|t| t["template"] == "free_fall_lifeboat").unwrap();
        assert_eq!(boat["title"], "Free-fall lifeboat");
        let names: Vec<&str> = boat["inputs"].as_array().unwrap().iter().map(|i| i["name"].as_str().unwrap()).collect();
        assert_eq!(names, ["hull", "scale", "hull_length", "mass", "cg", "inertia", "drop_height", "ramp_angle", "slide_length", "water"]);
        let get = |n: &str| boat["inputs"].as_array().unwrap().iter().find(|i| i["name"] == n).unwrap().clone();
        assert_eq!(get("hull")["kind"], "file");
        assert_eq!(get("hull")["required"], true);
        assert_eq!(get("hull_length")["required"], false, "optional inputs may be left empty");
        assert_eq!(get("cg")["kind"], "vector");
        assert_eq!(get("ramp_angle")["unit"], "°");
        assert!((get("ramp_angle")["default"].as_f64().unwrap() - 0.6109).abs() < 1e-3, "defaults are SI");
        assert!(get("drop_height")["help"].as_str().unwrap().contains("calm water"), "help comes from the doc comments");
        let tunnel = f.iter().find(|t| t["template"] == "wind_tunnel").unwrap();
        assert!(tunnel["purpose"].as_str().unwrap().ends_with('.') && !tunnel["purpose"].as_str().unwrap().contains("Inputs"));
        assert_eq!(tunnel["inputs"].as_array().unwrap().len(), 5);
        let ground = tunnel["inputs"].as_array().unwrap().iter().find(|i| i["name"] == "ground").unwrap();
        assert_eq!((ground["kind"].as_str(), ground["default"].as_bool(), ground["required"].as_bool()), (Some("bool"), Some(false), Some(false)));
        // the flow inside a part needs its part, and is water at walking speed unless told otherwise
        let pipe = f.iter().find(|t| t["template"] == "internal_flow").unwrap();
        assert_eq!(pipe["title"], "Flow inside a part");
        let of: Vec<[&Value; 3]> = pipe["inputs"].as_array().unwrap().iter().map(|i| ["name", "required", "default"].map(|k| &i[k])).collect();
        assert_eq!(of[0][..2], [&json!("part"), &json!(true)]);
        assert_eq!(of[1..], [[&json!("scale"), &json!(false), &Value::Null], [&json!("speed"), &json!(false), &json!(1.0)], [&json!("fluid"), &json!(false), &json!("Water")]]);
        // the wind round buildings needs only them: in metres, in a suburb
        let town = f.iter().find(|t| t["template"] == "wind_comfort").unwrap();
        let of: Vec<[&Value; 3]> = town["inputs"].as_array().unwrap().iter().map(|i| ["name", "required", "default"].map(|k| &i[k])).collect();
        assert_eq!(of[0][..2], [&json!("buildings"), &json!(true)]);
        assert_eq!(of[1..], [[&json!("scale"), &json!(false), &json!(1.0)], [&json!("land"), &json!(false), &json!("suburb")], [&json!("level"), &json!(false), &json!("draft")], [&json!("weather"), &json!(false), &Value::Null]]);
        // a file input says which files it takes
        let files = |t: &Value, name: &str| t["inputs"].as_array().unwrap().iter().find(|i| i["name"] == name).unwrap()["files"].clone();
        assert_eq!((files(tunnel, "part"), files(boat, "hull")), (json!(["stl", "3mf", "step", "stp"]), json!(["stl"])));
        // every label explains itself on hover
        for i in f.iter().flat_map(|t| t["inputs"].as_array().unwrap()) {
            let l = i["label"].as_str().unwrap();
            assert!(crate::glossary::lookup(l).is_some(), "no glossary entry for the input label \"{l}\"");
        }
        for t in &f {
            assert!(crate::glossary::lookup(t["title"].as_str().unwrap()).is_some(), "{}", t["title"]);
        }
        // the form's defaults make inputs the template takes
        for t in &f {
            let mut inputs = json!({"template": t["template"]});
            for i in t["inputs"].as_array().unwrap() {
                let v = if i["kind"] == "file" { json!("part.stl") } else { i["default"].clone() };
                if !v.is_null() {
                    inputs[i["name"].as_str().unwrap()] = v;
                }
            }
            serde_json::from_value::<fluidcraft::model::TemplateInputs>(inputs.clone()).unwrap_or_else(|e| panic!("{inputs}: {e}"));
        }
    }
}
