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
//! in radians and shown in degrees, a temperature in kelvin and shown in °C).
//!
//! A template that sets up more than the flow around its part has a module of its own, which makes
//! the case of the commands that anyone can give ([`make`]): [`building`] and [`hot_part`].

mod building;
mod hot_part;

use crate::commands::{bad, find_file, parts_add, ApiError, PartsAdd, PlacementIn};
use crate::session::Session;
use fluidcraft::case::Case;
use fluidcraft::model::{HotPart, TemplateInputs, WindOnBuilding};
use fluidcraft::parts::{file_has_unit, LengthUnit, PartSource, Pivot};
use serde_json::{json, Map, Value};
use std::path::Path;

/// What sets up the case of one template, and gives its notes.
type SetUp<'a> = Box<dyn Fn(&mut Session) -> Result<Vec<String>, ApiError> + 'a>;

/// Set up the case of a template that has a module of its own, the whole of it or nothing: when a
/// step fails, the session has the case and the run it had. Its notes; None for the other templates.
pub(crate) fn make(s: &mut Session, inputs: &TemplateInputs) -> Option<Result<Vec<String>, ApiError>> {
    let set_up: SetUp = match inputs {
        TemplateInputs::WindOnBuilding(b) => Box::new(move |s| building::set_up(s, b)),
        TemplateInputs::HotPart(h) => Box::new(move |s| hot_part::set_up(s, h)),
        _ => return None,
    };
    let (before, run) = (s.snapshot(""), s.run.take());
    (s.case, s.case_path, s.part) = (Case::from_template(inputs), None, None);
    let made = set_up(s);
    match &made {
        Ok(_) => {
            s.another_case();
            s.versions.clear();
        }
        Err(_) => {
            s.restore(before);
            s.run = run;
        }
    }
    Some(made)
}

/// Import `file` as the part of the case, turned by `turn` degrees about the vertical axis. `scale`
/// is the metres of an STL file's unit; without it, a part larger than `largest` units is taken to be
/// in millimetres. The part's name, and a note when its unit was taken from its size.
fn import(s: &mut Session, file: &Path, scale: Option<f64>, largest: f64, turn: f64) -> Result<(String, Option<String>), ApiError> {
    let file = find_file(s, file)?;
    let mut note = None;
    let unit = match scale {
        _ if file_has_unit(&file) => LengthUnit::default(),
        Some(m) => LengthUnit::of_metres(m).ok_or_else(|| {
            let units: Vec<String> = LengthUnit::ALL.iter().map(|u| format!("{} ({})", u.metres(), u.label())).collect();
            bad(format!("scale is the length of the file's unit in metres, one of {}, not {m}", units.join(", ")))
        })?,
        None => {
            let tris = fluidcraft::stl::read_stl(&file).map_err(|e| bad(format!("{}: {e}", file.display())))?;
            let (lo, hi) = fluidcraft::geometry::TriMesh::new(tris).aabb();
            let unit = LengthUnit::guess_beyond((0..3).map(|a| hi[a] - lo[a]).fold(0.0, f64::max), largest);
            let name = file.file_name().map_or_else(|| file.display().to_string(), |n| n.to_string_lossy().into_owned());
            note = Some(format!("the unit of {name} is taken to be {}", unit.label()));
            unit
        }
    };
    let placement = PlacementIn { translate: [0.0; 3], rotate: [0.0, 0.0, turn], scale: 1.0, pivot: Pivot::Centre, frame: None };
    let r = parts_add(s, PartsAdd { name: None, source: PartSource::Discrete { file, unit, solid: None }, placement: Some(placement) })?;
    let name = r.json["added"]["name"].as_str().unwrap_or_default().to_string();
    Ok((name, note))
}

/// How the part `name` stands where nothing blows.
pub(crate) fn stands_still(name: &str, (lo, hi): ([f64; 3], [f64; 3])) -> String {
    let [long, wide, high] = [0, 1, 2].map(|a| crate::changes::with_unit(hi[a] - lo[a], "m"));
    format!("{name} is {long} along X, {wide} along Y and {high} high, along Z")
}

/// How the part `name` stands in the stream, "the wind" or "the flow", which runs along +X: whoever sees no picture of the case
/// finds here that it lies on its side, or meets the flow with its back.
pub(crate) fn stands(name: &str, (lo, hi): ([f64; 3], [f64; 3]), stream: &str) -> String {
    let [long, wide, high] = [0, 1, 2].map(|a| crate::changes::with_unit(hi[a] - lo[a], "m"));
    format!("{name} is {long} along {stream}, {wide} across it and {high} high")
}

/// The box around the part, m: its lowest and its highest corner.
fn part_box(s: &Session) -> Result<([f64; 3], [f64; 3]), ApiError> {
    s.part_box().filter(|(lo, hi)| (0..3).all(|a| hi[a] > lo[a])).ok_or_else(|| bad("the part has no volume: it is flat, or its file is empty"))
}

/// Run command `id` as a step of a template.
fn step(s: &mut Session, id: &str, params: Value) -> Result<Value, ApiError> {
    crate::commands::run_inside(s, id, params).map(|o| o.json)
}

/// The name of the case's region.
fn region(s: &Session) -> Result<String, ApiError> {
    s.case.setup.regions.get(0).map(|r| r.name.clone()).ok_or_else(|| bad("the case has no region"))
}

/// A scene of `part` coloured by `field`, seen from the front, from a side and from above. The
/// colours span what the part itself has, so its hottest spot stands out also where the air is far
/// colder. Its colour bar is read in `unit`, or without one in the preferred unit.
fn picture(s: &mut Session, part: &str, field: &str, map: &str, unit: Option<&str>) -> Result<(), ApiError> {
    let (lo, hi) = part_box(s)?;
    let l = (0..3).map(|a| hi[a] - lo[a]).fold(0.0, f64::max);
    let middle = [0, 1, 2].map(|a| 0.5 * (lo[a] + hi[a]));
    let eye = [middle[0] - 2.0 * l, middle[1] - 2.0 * l, middle[2] + 1.2 * l];
    let (surfaces, _) = crate::scenes::shown_surfaces(&s.case, &[format!("geometry/{part}")]).map_err(bad)?;
    let scene = json!({
        "name": format!("{field} on {part}"), "type": "field", "outline": false,
        "view": {"type": "custom", "eye": eye, "target": middle, "up": [0.0, 0.0, 1.0]},
        "displayers": [{
            "name": part, "shape": {"type": "surfaces", "names": surfaces},
            "color": {"type": "field", "field": {"name": field}, "scale": {"map": map, "unit": unit.unwrap_or_default(), "range": {"type": "visible"}}}
        }]
    });
    step(s, "scene.add", json!({ "scene": scene })).map(|_| ())
}

/// One form per template, in the order of `list` (id, description):
/// `{template, title, purpose, description, inputs: [{name, label, kind, unit, default,
/// required, help, choices?, empty?, files?, metres_up_to?, or?, or_words?}]}`. `kind` is `file`,
/// `number`, `vector` (three numbers), `choice`, `bool` or `text`; `empty` says what leaving an
/// optional input empty means, `files` which file types a `file` may be (their extensions),
/// `metres_up_to` the largest size of an STL file that is taken to be in metres when its unit is
/// guessed, `or` the inputs that may be given instead of this one, each `{name, unit}`: the unit
/// typed with the number tells them apart; and `or_words` says so in words.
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
        "wind_on_building" => "Wind on a building".into(),
        "wind_comfort" => "Wind comfort round buildings".into(),
        "hot_part" => "Cooling a hot part".into(),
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
/// table's order, then any the table does not know (alphabetical). Those that another one's box takes
/// ([`instead`]) have none of their own.
fn fields(schema: &Value, id: &str) -> Vec<(String, Value, bool)> {
    let defs = schema.get("$defs").cloned().unwrap_or(Value::Null);
    let variants = schema.get("oneOf").and_then(Value::as_array).cloned().unwrap_or_default();
    let Some(v) = variants.iter().find(|v| tag_of(v) == Some(id)) else { return vec![] };
    let mut props = Map::new();
    let mut required: Vec<String> = vec![];
    collect(v, &defs, &mut props, &mut required, 0);
    props.remove("template");
    let mut names: Vec<String> = order(id).iter().map(|s| s.to_string()).filter(|n| props.contains_key(n)).collect();
    let taken = |k: &str| order(id).iter().any(|n| *n == k || instead(id, n).iter().any(|i| i.0 == k));
    names.extend(props.keys().filter(|k| !taken(k)).cloned());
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
    let or: Vec<Value> = instead(template, name).iter().map(|(name, unit)| json!({"name": name, "unit": unit})).collect();
    if !or.is_empty() {
        i["or"] = or.into();
    }
    i
}

/// The inputs that may be given instead of input `name`, with their units.
fn instead(template: &str, name: &str) -> &'static [(&'static str, &'static str)] {
    match (template, name) {
        ("internal_flow", "speed") => &[("flow", "m³/s"), ("mass_flow", "kg/s")],
        _ => &[],
    }
}

/// The order inputs are asked in.
fn order(template: &str) -> &'static [&'static str] {
    match template {
        "wind_tunnel" => &["part", "scale", "speed", "fluid", "ground"],
        "internal_flow" => &["part", "scale", "speed", "fluid"],
        "wind_on_building" => &["part", "scale", "speed", "wind_from", "land"],
        "hot_part" => &["part", "scale", "material", "heat", "fluid", "speed", "temperature"],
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
            "or_words": "or a flow: 120 L/min, 2 kg/s",
            "help": "How fast the fluid comes in at the inlet, or how much of it: type 120 L/min, 7 m³/h or 2 kg/s when you know the flow. The inlet is the first opening from low to high x. To make another opening the inlet, change its Type once the case is made."
        }),
        ("internal_flow", "fluid") => {
            let choices = ["Water", "Sea water", "Air"].map(|m| json!({"label": m, "value": m}));
            json!({"label": "Fluid", "kind": "choice", "choices": choices, "default": fluidcraft::model::InternalFlow::FLUID, "help": "A material of the library: its density and viscosity are those of the flow."})
        }
        ("wind_on_building", "part") => json!({
            "label": "Part",
            "kind": "file",
            "files": ["stl", "3mf", "step", "stp"],
            "help": "The building, or the group of buildings, as it stands: its height along Z, and closed underneath. Its lowest point is on the ground."
        }),
        ("wind_on_building" | "hot_part", "scale") => {
            let largest = if template == "hot_part" { HotPart::LARGEST } else { WindOnBuilding::LARGEST };
            json!({"label": "Units", "kind": "choice", "choices": units(true), "default": null, "metres_up_to": largest})
        }
        ("wind_on_building", "speed") => json!({
            "label": "Wind speed",
            "unit": "m/s",
            "default": WindOnBuilding::SPEED,
            "help": "10 m above the ground where the building stands. A weather station gives the wind over open land: in a suburb it is about three quarters of that, in a town centre about half."
        }),
        ("wind_on_building", "wind_from") => {
            let choices: Vec<Value> = crate::site::COMPASS.iter().enumerate().map(|(i, c)| json!({"label": sentence(c), "value": 45.0 * i as f64})).collect();
            json!({
                "label": "Wind from",
                "kind": "choice",
                "choices": choices,
                "default": WindOnBuilding::WEST,
                "help": "Where the wind comes from, with north along the drawing's +Y and east along its +X. The building is turned so that the wind runs along +X, the way of the tunnel."
            })
        }
        ("hot_part", "part") => json!({
            "label": "Part",
            "kind": "file",
            "files": ["stl", "3mf", "step", "stp"],
            "help": "The part that makes the heat, such as a heat sink with its chip, a motor or a lamp, in the way the flow meets it: the flow runs along +X."
        }),
        ("hot_part", "material") => {
            let choices: Vec<Value> = fluidcraft_case::solid::library().iter().map(|m| json!({"label": m.name, "value": m.name})).collect();
            json!({"label": "Material", "kind": "choice", "choices": choices, "default": HotPart::MATERIAL, "help": "What the part is made of: how well it conducts the heat to its surface."})
        }
        ("hot_part", "heat") => json!({"label": "Heat", "unit": "W", "default": HotPart::HEAT, "help": "The heat the part makes, spread evenly over its volume."}),
        ("hot_part", "fluid") => {
            let choices = ["Air", "Water", "Sea water"].map(|m| json!({"label": m, "value": m}));
            json!({"label": "Fluid", "kind": "choice", "choices": choices, "default": "Air", "help": "What flows past the part and carries the heat away."})
        }
        ("hot_part", "speed") => {
            json!({"label": "Velocity", "unit": "m/s", "default": HotPart::SPEED, "help": "How fast the air or water comes, before it meets the part. Give 0 where nothing blows: the part's own warmth then sets it in motion."})
        }
        ("hot_part", "temperature") => {
            json!({"label": "Temperature", "unit": "°C", "default": HotPart::TEMPERATURE, "help": "The temperature of the air or water before it meets the part."})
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
        ("wind_on_building" | "wind_comfort", "land") => {
            use fluidcraft_case::wind::Land;
            let choices = Land::ALL.map(|l| json!({"label": l.label(), "value": l}));
            let usual = if template == "wind_on_building" { WindOnBuilding::LAND } else { Land::default() };
            json!({"label": "Terrain", "kind": "choice", "choices": choices, "default": usual, "help": "What the wind comes in over before it reaches the buildings: the rougher the land, the slower the wind near the ground."})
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
        // the wind on a building: where it comes from and how rough the land is are picked in words
        let of = |id: &str| f.iter().find(|t| t["template"] == id).unwrap();
        let get = |t: &Value, n: &str| t["inputs"].as_array().unwrap().iter().find(|i| i["name"] == n).unwrap().clone();
        let picked = |i: &Value| i["choices"].as_array().unwrap().iter().find(|c| c["value"] == i["default"]).unwrap()["label"].clone();
        let house = of("wind_on_building");
        assert_eq!((picked(&get(house, "wind_from")), picked(&get(house, "land"))), (json!("West"), json!("Farmland, scattered houses")));
        assert_eq!((get(house, "part")["required"].as_bool(), get(house, "scale")["metres_up_to"].as_f64()), (Some(true), Some(1000.0)));
        // a hot part: a solid of the library, and a temperature typed in °C
        let sink = of("hot_part");
        assert_eq!((picked(&get(sink, "material")), get(sink, "scale")["metres_up_to"].as_f64()), (json!("Aluminium"), Some(3.0)));
        assert_eq!((&get(sink, "temperature")["unit"], &get(sink, "temperature")["default"], &get(sink, "heat")["unit"]), (&json!("°C"), &json!(293.15), &json!("W")));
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
