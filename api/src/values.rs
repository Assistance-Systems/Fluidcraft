// SPDX-License-Identifier: AGPL-3.0-or-later
//! Explainable automatic values (WP-UX-13). Every `Resolved` value in the setup (launch
//! friction, panel size, hand-off height, and whatever later streams add) is found by its tree
//! node and field name: `value.explain` says why it is what it is, `value.set` overrides and
//! locks it (with units: "0.3 m"), `value.reset` hands it back to FluidCraft, and `value.list`
//! shows them all, or only the ones you changed.
//!
//! This works on the setup's JSON form, so a new `Resolved` field anywhere in the setup is
//! covered without new code.

use fluidcraft_case::setup::Setup;
use fluidcraft_case::units::{written, Dim, Quantity};
use serde_json::{json, Value};

/// Field names with a known dimension, for unit-aware input.
pub fn field_dim(field: &str) -> Option<Dim> {
    Some(match field {
        "friction" => Dim::NONE,
        "drag_area" => Dim::AREA,
        "handoff_height"
        | "size"
        | "ramp_end_height"
        | "slide_length"
        | "level"
        | "length"
        | "domain_length"
        | "domain_width"
        | "domain_depth"
        | "domain_height"
        | "band"
        | "band_cell"
        | "hull_zone"
        | "hull_cell"
        | "entry_radius"
        | "entry_cell"
        | "background_cell_at_hull_zone"
        | "length_scale"
        | "reference_length" => Dim::LENGTH,
        // cavitation: absolute pressures and the reference speed
        "vapour_pressure" | "reference_pressure" => Dim::PRESSURE,
        "reference_speed" => Dim::VELOCITY,
        // surface tension: a force per length, N/m
        "coefficient" => Dim::FORCE_PER_LENGTH,
        // evaporation and condensation at a free surface (the Lee model)
        "saturation_temperature" => Dim::TEMPERATURE,
        "latent_heat" => Dim::SPECIFIC_ENERGY,
        "evaporation_coefficient" | "condensation_coefficient" => Dim::FREQUENCY,
        // inlet turbulence: "5 %" or 0.05; a viscosity ratio is a plain number
        "intensity" | "viscosity_ratio" => Dim::NONE,
        "strength" => Dim::FREQUENCY,
        "ramp_angle" => Dim::ANGLE,
        "time_step" | "dt" => Dim::TIME,
        "speed" => Dim::VELOCITY,
        // what an inlet brings, and what an outlet is to let out
        "volume_flow_rate" => Dim::VOLUME_FLOW,
        "mass_flow_rate" | "mass_flow" | "target_mass_flow" => Dim::MASS_FLOW,
        "total_pressure" => Dim::PRESSURE,
        // far-field noise
        "panel_size" => Dim::LENGTH,
        "speed_of_sound" => Dim::VELOCITY,
        "sample_every" => Dim::NONE,
        _ => return None,
    })
}

/// The JSON object at a tree node path such as `bodies/Lifeboat/launch` or `regions/Sea/Hull`.
pub fn node_mut<'a>(setup: &'a mut Value, node: &str) -> Result<&'a mut Value, String> {
    fluidcraft_case::params::setup_node_mut(setup, node)
}

fn is_resolved(v: &Value) -> bool {
    v.get("value").is_some() && v.get("source").and_then(|s| s.get("kind")).is_some() && v.get("locked").is_some()
}

fn explain(name: &str, v: &Value) -> String {
    let val = &v["value"];
    match v["source"]["kind"].as_str() {
        Some("user") => format!("{name} = {val} was set by you and is locked; reset it to let FluidCraft choose."),
        _ => {
            let mut s = format!("{name} = {val} is automatic: {}", v["source"]["formula"].as_str().unwrap_or("built-in default"));
            let inputs: Vec<String> =
                v["source"]["inputs"].as_array().into_iter().flatten().map(|i| format!("{} = {}", i["name"].as_str().unwrap_or(""), i["value"].as_str().unwrap_or(""))).collect();
            if !inputs.is_empty() {
                s.push_str(&format!(", with {}", inputs.join(", ")));
            }
            s.push('.');
            if v["locked"] == true {
                s.push_str(" It is locked, so it will not follow changes to these inputs.");
            }
            s
        }
    }
}

/// Every `Resolved` value under `v`, as (node path, field, value).
fn walk(v: &Value, path: &str, out: &mut Vec<(String, String, Value)>) {
    match v {
        Value::Object(m) => {
            let here = match m.get("name").and_then(Value::as_str) {
                Some(n) if !path.is_empty() => format!("{path}/{n}"),
                _ => path.to_string(),
            };
            for (k, x) in m {
                if is_resolved(x) {
                    out.push((here.clone(), k.clone(), x.clone()));
                } else if k == "boundaries" {
                    walk(x, &here, out);
                } else if k == "sources" && path == "acoustics" {
                    // far-field noise's source surfaces: acoustics/sources/<name>
                    walk(x, &format!("{here}/{k}"), out);
                } else if x.is_object() {
                    walk(x, &format!("{here}/{k}"), out);
                }
            }
        }
        Value::Array(a) => a.iter().for_each(|x| walk(x, path, out)),
        _ => {}
    }
}

pub fn list(setup: &Setup, changed_only: bool) -> Value {
    let j = serde_json::to_value(setup).unwrap_or_default();
    let mut found = vec![];
    for (folder, key) in [
        ("materials", "materials"),
        ("geometry", "parts"),
        ("physics", "physics"),
        ("regions", "regions"),
        ("bodies", "bodies"),
        ("panels", "panels"),
        ("frames", "frames"),
        ("acoustics", "acoustics"),
    ] {
        walk(&j[key], folder, &mut found);
    }
    let values: Vec<Value> = found
        .into_iter()
        .filter(|(_, _, v)| !changed_only || v["source"]["kind"] == "user" || v["locked"] == true)
        .map(|(node, field, v)| json!({"node": node, "field": field, "value": v["value"], "auto": v["source"]["kind"] == "auto", "locked": v["locked"], "explain": explain(&field, &v)}))
        .collect();
    // objects a template made that you changed
    let mut modified = vec![];
    let mut objs = vec![];
    fn objects(v: &Value, path: &str, out: &mut Vec<(String, Value)>) {
        if let Value::Array(a) = v {
            for o in a {
                let n = format!("{path}/{}", o["name"].as_str().unwrap_or(""));
                out.push((n.clone(), o["provenance"].clone()));
                objects(&o["boundaries"], &n, out);
            }
        }
    }
    for (folder, key) in [
        ("materials", "materials"),
        ("geometry", "parts"),
        ("physics", "physics"),
        ("regions", "regions"),
        ("bodies", "bodies"),
        ("panels", "panels"),
        ("frames", "frames"),
    ] {
        objects(&j[key], folder, &mut objs);
    }
    for (n, p) in objs {
        if p["kind"] == "user_modified" {
            modified.push(json!({"node": n, "template": p["template"]}));
        }
    }
    json!({"values": values, "changed_from_template": modified})
}

/// Read one value.
pub fn get(setup: &Setup, node: &str, field: &str) -> Result<Value, String> {
    let mut j = serde_json::to_value(setup).map_err(|e| e.to_string())?;
    let o = node_mut(&mut j, node)?;
    let v = o.get(field).ok_or_else(|| format!("{node} has no field \"{field}\""))?;
    if !is_resolved(v) {
        return Err(format!("{node}/{field} is a plain setting, not an automatic value; change it with the object's set command"));
    }
    Ok(
        json!({"node": node, "field": field, "value": v["value"], "auto": v["source"]["kind"] == "auto", "locked": v["locked"], "source": v["source"], "explain": explain(field, v)}),
    )
}

/// Override (`Some(text or number)`) or reset (`None`) one value. Returns the new setup.
pub fn change(setup: &Setup, node: &str, field: &str, new: Option<&Value>) -> Result<Setup, String> {
    let mut j = serde_json::to_value(setup).map_err(|e| e.to_string())?;
    {
        let o = node_mut(&mut j, node)?;
        let v = o.get_mut(field).ok_or_else(|| format!("{node} has no field \"{field}\""))?;
        if !is_resolved(v) {
            return Err(format!("{node}/{field} is a plain setting, not an automatic value"));
        }
        // a word as the settings name it: "Adaptive (Courant)" is adaptive
        let word = |t: &str| t.split(" (").next().unwrap_or(t).trim().to_lowercase().replace([' ', '-'], "_");
        match new {
            Some(x) => {
                let mut si = match x {
                    Value::String(t) => match field_dim(field) {
                        Some(d) => json!(Quantity::parse_as(t, d)?),
                        // a choice (e.g. body_mesh_motion = "overset") stays a word
                        None if v["value"].is_string() => json!(word(t)),
                        // a kind of setting (time_stepping = "adaptive"), with that kind's defaults
                        None if v["value"].get("type").is_some() => json!({"type": word(t)}),
                        None => json!(t.trim().parse::<f64>().map_err(|_| format!("\"{t}\" is not a number"))?),
                    },
                    // some of a setting's values (time_stepping = {"target_max_courant": 1}): the
                    // others stay
                    Value::Object(o) if !o.contains_key("type") && v["value"].get("type").is_some() => {
                        let mut all = v["value"].clone();
                        for (k, x) in o {
                            all[k] = x.clone();
                        }
                        all
                    }
                    other => other.clone(),
                };
                // a count as JSON clients write it: 4.0 is the whole number 4 (the count is read as an integer)
                if let Some(c) = si.get_mut("max_alpha_substeps") {
                    let whole = c.as_f64().filter(|f| c.is_f64() && f.fract() == 0.0 && (0.0..=1e15).contains(f));
                    if let Some(f) = whole {
                        *c = json!(f as u64);
                    }
                }
                v["value"] = si;
                v["source"] = json!({"kind": "user"});
                v["locked"] = json!(true);
            }
            None => v["locked"] = json!(false),
        }
    }
    let mut s: Setup = serde_json::from_value(j).map_err(|e| format!("the value does not fit: {e}"))?;
    s.meshes_as_in(setup);
    s.refresh_auto();
    Ok(s)
}

// ---- the solver's automatic values (they live in the case, not in the setup)

/// Tree node of the solver, as `value.*` takes it.
pub const SOLVER_NODE: &str = "solvers/solver";

/// The solver's values `value.*` takes (and the finite-volume numerics,
/// [`fluidcraft_case::numerics::FIELDS`]).
pub const SOLVER_FIELDS: [&str; 11] = [
    "collision", "precision", "step_size", "threads", "frozen", "device", "linear_solver", "amg_cycle", "amg_pre_sweeps", "amg_post_sweeps", "amg_min_cells",
];

/// The pressure solver's values (the finite-volume solvers').
pub const LINEAR_SOLVER_FIELDS: [&str; 5] = ["linear_solver", "amg_cycle", "amg_pre_sweeps", "amg_post_sweeps", "amg_min_cells"];

/// Every value of the solver, for messages.
fn solver_fields() -> String {
    SOLVER_FIELDS.iter().chain(fluidcraft_case::numerics::FIELDS.iter()).copied().collect::<Vec<_>>().join(", ")
}

/// Whether tree node `node` is the solver ("solvers/solver", also "solvers" or "solver").
pub(crate) fn is_solver_node(node: &str) -> bool {
    matches!(node.trim_matches('/'), "solvers/solver" | "solvers" | "solver")
}

/// The solver's automatic values as `value.list` rows.
pub fn solver_rows(case: &fluidcraft::case::Case, changed_only: bool) -> Vec<Value> {
    let mut v = vec![];
    if let Some(r) = case.solver.collision_choice.as_ref().filter(|r| !changed_only || r.locked) {
        v.push(collision_json(r));
    }
    let p = precision_of(case);
    if !changed_only || p.locked {
        v.push(precision_json(case, &p));
    }
    let n = step_size_of(case);
    if !changed_only || n.locked {
        v.push(step_size_json(&n));
    }
    for f in LINEAR_SOLVER_FIELDS {
        if let Some(Ok(row)) = linear_solver_json(case, f) {
            if !changed_only || row["locked"] == true {
                v.push(row);
            }
        }
    }
    if is_fv(case) && (!changed_only || case.solver.numerics.threads.is_some()) {
        v.push(threads_json(case));
    }
    if let Some(d) = device_json(case).filter(|d| !changed_only || d["locked"] == true) {
        v.push(d);
    }
    if case.numerics_refused().is_none() {
        if !changed_only || !case.solver.numerics.frozen.is_empty() {
            v.push(frozen_json(case));
        }
        let shape = case.numerics_shape();
        v.extend(case.solver.numerics.rows(shape).iter().filter(|r| !changed_only || r.value.locked).map(numerics_json));
    }
    v
}

/// A numerics value as a `value.list` row: with `used` false when this run does not take it
/// (no turbulence model, no heat, a run in time), and why.
/// An order's row gives its id ("first", "second") with its `choices` and `value_label`.
fn numerics_json(r: &fluidcraft_case::numerics::Row) -> Value {
    use fluidcraft_case::numerics::{FvNumerics, Kind};
    let value = match r.kind {
        Kind::Count => json!(r.value.value as u64),
        Kind::Factor => json!(r.value.value),
        Kind::Order => json!(r.order().map(|o| o.id())),
    };
    let mut explain = r.explain();
    if !r.used {
        explain.push_str(match r.field {
            "turbulence_relaxation" | "turbulence_convection" => " This run has no RANS turbulence model, so it does not use it.",
            "energy_relaxation" => " Only steady runs with heat or transported scalars use it.",
            "start_iterations" => " Only steady runs use it.",
            "time_order" => " Only runs in time use it.",
            _ => " This run does not use it.",
        });
    }
    let mut v = json!({"node": SOLVER_NODE, "field": r.field, "label": r.label, "value": value, "auto": r.value.is_auto(), "locked": r.value.locked, "source": r.value.source, "used": r.used, "explain": explain});
    if let Some(c) = FvNumerics::choices(r.field) {
        v["choices"] = c.iter().map(|(o, label)| json!({"id": o.id(), "label": label})).collect();
        v["value_label"] = json!(r.words());
    }
    v
}

/// Whether the case runs on a finite-volume solver (which has CPU threads).
fn is_fv(case: &fluidcraft::case::Case) -> bool {
    !matches!(case.solver.method, fluidcraft::case::SolverMethod::Lbm { .. })
}

/// The CPU threads of a finite-volume run as a `value.list` row.
fn threads_json(case: &fluidcraft::case::Case) -> Value {
    let r = case.solver.numerics.threads_row();
    json!({"node": SOLVER_NODE, "field": "threads", "label": "CPU threads", "value": r.value, "auto": r.is_auto(), "locked": r.locked, "source": r.source, "explain": r.explain("CPU threads")})
}

/// The equations the run leaves unsolved as a `value.list` row: `value` is the list of their ids
/// (empty: every equation is solved), `equations` the equations this run has, each with whether
/// it is frozen.
fn frozen_json(case: &fluidcraft::case::Case) -> Value {
    use fluidcraft_case::numerics::Equation;
    let n = &case.solver.numerics;
    let r = n.frozen_row();
    let have = Equation::of_shape(case.numerics_shape());
    let ids: Vec<&str> = Equation::ALL.into_iter().filter(|e| n.is_frozen(*e)).map(Equation::id).collect();
    let equations: Vec<Value> = have.iter().map(|e| json!({"id": e.id(), "label": e.label(), "frozen": n.is_frozen(*e)})).collect();
    let mut explain = r.explain("Frozen equations");
    explain.push_str(" A frozen equation is not solved: its fields stay as they are while the others go on (STAR-CCM+: Freeze Flow; Fluent: Equations).");
    json!({"node": SOLVER_NODE, "field": "frozen", "label": "Frozen equations", "value": ids, "value_label": r.value, "auto": r.is_auto(), "locked": r.locked, "source": r.source, "equations": equations, "explain": explain})
}

/// Freeze the equations in `new` (ids or labels in a list, or in one text, "flow, energy"), or
/// solve them all again (`None`, or an empty list).
fn change_frozen(case: &mut fluidcraft::case::Case, new: Option<&Value>) -> Result<(), String> {
    use fluidcraft_case::numerics::Equation;
    if let Some(why) = case.numerics_refused() {
        return Err(why.into());
    }
    let word = |v: &Value| -> Result<Equation, String> {
        let t = v.as_str().ok_or_else(|| format!("{v} is not an equation: give flow, turbulence or energy"))?;
        Equation::parse(t).ok_or_else(|| format!("\"{t}\" is not an equation: give flow, turbulence or energy"))
    };
    let list: Option<Vec<Equation>> = match new {
        None | Some(Value::Null) => None,
        Some(Value::Array(a)) => Some(a.iter().map(word).collect::<Result<_, _>>()?),
        Some(Value::String(t)) => Some(t.split([',', ';']).map(str::trim).filter(|w| !w.is_empty() && !w.eq_ignore_ascii_case("none")).map(|w| word(&Value::String(w.into()))).collect::<Result<_, _>>()?),
        Some(other) => return Err(format!("{other} is not a list of equations: give flow, turbulence and energy")),
    };
    let shape = case.numerics_shape();
    case.solver.numerics.set_frozen(list, shape)
}

/// The device of the run, as a `value.list` row: the lattice solver's GPU when one is found
/// (automatic, as the case has always been) or the CPU (yours); the finite-volume solvers' automatic
/// device (the density-based one too). None for a solver with no choice of device.
fn device_json(case: &fluidcraft::case::Case) -> Option<Value> {
    use fluidcraft::case::SolverMethod;
    let choices = json!([{"id": "gpu", "label": "GPU"}, {"id": "cpu", "label": "CPU"}]);
    match &case.solver.method {
        SolverMethod::Lbm { gpu, .. } => {
            let (value, word) = if *gpu { ("gpu", "the GPU when one is found") } else { ("cpu", "the CPU") };
            Some(json!({
                "node": SOLVER_NODE, "field": "device", "label": "Run on", "value": value, "auto": *gpu, "locked": !*gpu,
                "source": if *gpu { json!({"kind": "auto", "rule": "solver.device"}) } else { json!({"kind": "user"}) },
                "choices": choices,
                "explain": if *gpu { format!("Run on is {word} (automatic: the GPU when one is found; a GPU that cannot take the grid falls back to the CPU)") } else { format!("Run on is {word}, set by you") },
            }))
        }
        _ => {
            let r = case.solver.numerics.device_row();
            let explain = if r.is_auto() {
                format!("Run on is automatic: {} A case the GPU cannot take (the run names what it lacks before it starts) stays on the CPU.", match &r.source { fluidcraft_case::resolved::Source::Auto { formula, .. } => format!("{formula}."), _ => String::new() })
            } else {
                format!("Run on is {}, set by you. A case the GPU cannot take runs on the CPU, and the run says why before it starts.", r.value.id().to_uppercase())
            };
            Some(json!({
                "node": SOLVER_NODE, "field": "device", "label": "Run on", "value": r.value.id(), "auto": r.is_auto(), "locked": r.locked,
                "source": r.source, "choices": choices, "explain": explain,
            }))
        }
    }
}

/// Set the CPU threads (a whole number) or hand them back (`None`: all the cores).
fn change_threads(case: &mut fluidcraft::case::Case, new: Option<&Value>) -> Result<(), String> {
    if !is_fv(case) {
        return Err("CPU threads belong to the finite-volume solvers; this case uses the lattice Boltzmann solver, which runs on the GPU or on all the cores of the CPU".into());
    }
    let n = match new {
        Some(Value::Number(x)) => Some(x.as_f64().unwrap_or(f64::NAN)),
        Some(Value::String(t)) => Some(t.split_whitespace().next().unwrap_or("").parse::<f64>().map_err(|_| format!("\"{t}\" is not a number of threads"))?),
        Some(other) => return Err(format!("{other} is not a number of threads")),
        None => None,
    };
    case.solver.numerics.set_threads(n)
}

/// Pick the device (`"gpu"`, `"cpu"`) or hand the choice back (`None`: the GPU when one is found).
fn change_device(case: &mut fluidcraft::case::Case, new: Option<&Value>) -> Result<(), String> {
    let pick = |v: &Value| -> Result<bool, String> {
        match v.as_str().map(|t| t.trim().to_ascii_lowercase()) {
            Some(t) if t == "gpu" || t.starts_with("gpu ") => Ok(true),
            Some(t) if t == "cpu" || t.starts_with("cpu ") => Ok(false),
            _ => Err(format!("{v} is not a device: give \"gpu\" or \"cpu\"")),
        }
    };
    match &mut case.solver.method {
        fluidcraft::case::SolverMethod::Lbm { gpu, .. } => {
            *gpu = match new {
                Some(v) => pick(v)?,
                None => true,
            };
            Ok(())
        }
        _ => {
            let d = match new {
                Some(v) => Some(if pick(v)? { fluidcraft_case::numerics::RunDevice::Gpu } else { fluidcraft_case::numerics::RunDevice::Cpu }),
                None => None,
            };
            case.solver.numerics.set_device(d);
            Ok(())
        }
    }
}

/// How many steps Step runs, automatic (one) when the case has no count of yours.
fn step_size_of(case: &fluidcraft::case::Case) -> fluidcraft_case::Resolved<usize> {
    case.solver.step_size.clone().filter(|r| r.locked).unwrap_or_else(fluidcraft::case::auto_step_size)
}

fn step_size_json(r: &fluidcraft_case::Resolved<usize>) -> Value {
    json!({"node": SOLVER_NODE, "field": "step_size", "label": "Step", "value": r.value, "auto": r.is_auto(), "locked": r.locked, "source": r.source, "explain": r.explain("Step")})
}

/// Set (`Some`: a whole number of steps, at least 1) or hand back (`None`) the count Step runs.
fn change_step_size(case: &mut fluidcraft::case::Case, new: Option<&Value>) -> Result<(), String> {
    case.solver.step_size = match new {
        Some(v) => {
            let n = match v {
                Value::Number(x) => x.as_f64().unwrap_or(f64::NAN),
                Value::String(t) => t.split_whitespace().next().unwrap_or("").parse::<f64>().map_err(|_| format!("\"{t}\" is not a number of steps"))?,
                other => return Err(format!("{other} is not a number of steps")),
            };
            if !(n >= 1.0 && n.fract() == 0.0 && n <= 1e9) {
                return Err("Step runs a whole number of steps, at least 1".into());
            }
            Some(fluidcraft_case::Resolved::user(n as usize))
        }
        None => None,
    };
    Ok(())
}

/// The solver's precision, automatic when the case has no choice yet.
fn precision_of(case: &fluidcraft::case::Case) -> fluidcraft_case::Resolved<fluidcraft::case::Precision> {
    case.solver.precision.clone().unwrap_or_else(|| fluidcraft::preflight::auto_precision(&case.solver.method))
}

fn precision_json(case: &fluidcraft::case::Case, r: &fluidcraft_case::Resolved<fluidcraft::case::Precision>) -> Value {
    let mut explain = fluidcraft::preflight::explain_precision(r);
    if !fluidcraft::preflight::precision_available(&case.solver.method, r.value) {
        explain.push_str(" This precision is not available for this solver yet; runs use the automatic one.");
    }
    json!({"node": SOLVER_NODE, "field": "precision", "value": r.value, "label": r.value.label(&case.solver.method), "auto": r.is_auto(), "locked": r.locked, "source": r.source, "explain": explain})
}

/// One of the pressure solver's values as a `value.list` row (an error, which `value.list` leaves
/// out and `value.explain` gives, for a solver without a pressure equation). `linear_solver` is a choice among
/// "auto", "dic" and "amg" with the solver the case resolves to in `resolved`.
fn linear_solver_json(case: &fluidcraft::case::Case, field: &str) -> Option<Result<Value, String>> {
    use fluidcraft::linear_solver as ls;
    if let Some(why) = case.linear_solver_refused() {
        return Some(Err(why.into()));
    }
    let o = &case.solver.amg;
    let amg_used = !matches!(case.solver.linear_solver, ls::LinearSolver::Dic);
    let note = if amg_used { "" } else { " The pressure solver is DIC, so a run does not use it." };
    let user = |locked: bool, name: &str, v: String| -> (Value, String) {
        let source = if locked { json!({"kind": "user"}) } else { json!({"kind": "auto", "rule": "solver.amg.default", "formula": "the multigrid's default", "inputs": []}) };
        let explain = if locked { format!("{name} = {v} was set by you and is locked; reset it to let FluidCraft choose.") } else { format!("{name} = {v} is automatic: the multigrid's default.") };
        (source, explain + note)
    };
    let d = ls::AmgOptions::default();
    let row = |field: &str, label: &str, value: Value, text: String, locked: bool| {
        let (source, explain) = user(locked, label, text);
        json!({"node": SOLVER_NODE, "field": field, "label": label, "value": value, "auto": !locked, "locked": locked, "source": source, "used": amg_used, "explain": explain})
    };
    Some(Ok(match field {
        "linear_solver" => {
            let r = ls::resolved(case);
            let mut v = json!({"node": SOLVER_NODE, "field": "linear_solver", "label": "Pressure solver", "value": case.solver.linear_solver.id(), "value_label": case.solver.linear_solver.label(),
                "resolved": r.value.id(), "auto": r.is_auto(), "locked": r.locked, "source": r.source, "explain": ls::explain(case), "cells": ls::mesh_cells(case)});
            v["choices"] = [ls::LinearSolver::Auto, ls::LinearSolver::Dic, ls::LinearSolver::Amg].iter().map(|c| json!({"id": c.id(), "label": c.label()})).collect();
            v
        }
        "amg_cycle" => row("amg_cycle", "AMG cycle", json!(o.cycle.label()), o.cycle.label().into(), o.cycle != d.cycle),
        "amg_pre_sweeps" => row("amg_pre_sweeps", "AMG pre-sweeps", json!(o.pre_sweeps), o.pre_sweeps.to_string(), o.pre_sweeps != d.pre_sweeps),
        "amg_post_sweeps" => row("amg_post_sweeps", "AMG post-sweeps", json!(o.post_sweeps), o.post_sweeps.to_string(), o.post_sweeps != d.post_sweeps),
        "amg_min_cells" => row("amg_min_cells", "Automatic AMG from (cells)", json!(o.auto_min_cells), o.auto_min_cells.to_string(), o.auto_min_cells != d.auto_min_cells),
        _ => return None,
    }))
}

/// Set (`Some`) or reset (`None`) one of the pressure solver's values.
fn change_linear_solver(case: &mut fluidcraft::case::Case, field: &str, new: Option<&Value>) -> Result<(), String> {
    use fluidcraft::linear_solver as ls;
    if let Some(why) = case.linear_solver_refused() {
        return Err(why.into());
    }
    let d = ls::AmgOptions::default();
    let count = |v: &Value, min: usize| -> Result<usize, String> {
        let n = match v {
            Value::Number(x) => x.as_f64().unwrap_or(f64::NAN),
            Value::String(t) => t.trim().replace([' ', '_'], "").parse::<f64>().map_err(|_| format!("\"{t}\" is not a number"))?,
            other => return Err(format!("{other} is not a number")),
        };
        if n.is_finite() && n.fract() == 0.0 && n >= min as f64 && n <= 1e9 {
            Ok(n as usize)
        } else {
            Err(format!("give a whole number of at least {min}"))
        }
    };
    match field {
        "linear_solver" => {
            case.solver.linear_solver = match new {
                Some(v) => v.as_str().and_then(ls::LinearSolver::parse).ok_or_else(|| format!("{v} is not a pressure solver: give \"auto\", \"dic\" or \"amg\""))?,
                None => ls::LinearSolver::Auto,
            }
        }
        "amg_cycle" => {
            case.solver.amg.cycle = match new {
                Some(v) => v.as_str().and_then(ls::AmgCycle::parse).ok_or_else(|| format!("{v} is not an AMG cycle: give \"V\", \"W\" or \"F\""))?,
                None => d.cycle,
            }
        }
        "amg_pre_sweeps" => case.solver.amg.pre_sweeps = new.map_or(Ok(d.pre_sweeps), |v| count(v, 1))?,
        "amg_post_sweeps" => case.solver.amg.post_sweeps = new.map_or(Ok(d.post_sweeps), |v| count(v, 1))?,
        _ => case.solver.amg.auto_min_cells = new.map_or(Ok(d.auto_min_cells), |v| count(v, 1))?,
    }
    Ok(())
}

fn collision_json(r: &fluidcraft_case::Resolved<fluidcraft::solver::Collision>) -> Value {
    json!({"node": SOLVER_NODE, "field": "collision", "value": r.value, "auto": r.is_auto(), "locked": r.locked, "source": r.source, "explain": fluidcraft::preflight::explain_collision(r)})
}

/// `Some` when `node`/`field` is one of the solver's values: its explanation, or why not.
pub fn solver_get(case: &fluidcraft::case::Case, node: &str, field: &str) -> Option<Result<Value, String>> {
    if !is_solver_node(node) {
        return None;
    }
    Some(match (field, &case.solver.collision_choice) {
        ("collision", Some(r)) => Ok(collision_json(r)),
        ("collision", None) => Err("the collision model belongs to the lattice Boltzmann solver; this case uses another solver".into()),
        ("precision", _) => Ok(precision_json(case, &precision_of(case))),
        ("step_size", _) => Ok(step_size_json(&step_size_of(case))),
        (f, _) if LINEAR_SOLVER_FIELDS.contains(&f) => linear_solver_json(case, f).expect("a pressure solver field"),
        ("threads", _) if is_fv(case) => Ok(threads_json(case)),
        ("threads", _) => Err("CPU threads belong to the finite-volume solvers; this case uses the lattice Boltzmann solver".into()),
        ("frozen", _) => match case.numerics_refused() {
            None => Ok(frozen_json(case)),
            Some(why) => Err(why.into()),
        },
        ("device", _) => device_json(case).ok_or_else(|| "this solver has no choice of device".to_string()),
        (f, _) => match (case.solver.numerics.row(f, case.numerics_shape()), case.numerics_refused()) {
            (Some(r), None) => Ok(numerics_json(&r)),
            (Some(_), Some(why)) => Err(why.into()),
            (None, _) => Err(format!("the solver has no automatic value \"{field}\" (it has: {})", solver_fields())),
        },
    })
}

/// Override (`Some`) or reset (`None`) one of the solver's values. `None` when `node` is not
/// the solver.
pub fn solver_change(case: &mut fluidcraft::case::Case, node: &str, field: &str, new: Option<&Value>) -> Option<Result<(), String>> {
    use fluidcraft::case::SolverMethod;
    use fluidcraft::solver::Collision;
    if !is_solver_node(node) {
        return None;
    }
    if field == "precision" {
        return Some(change_precision(case, new));
    }
    if field == "step_size" {
        return Some(change_step_size(case, new));
    }
    if LINEAR_SOLVER_FIELDS.contains(&field) {
        return Some(change_linear_solver(case, field, new));
    }
    if field == "threads" {
        return Some(change_threads(case, new));
    }
    if field == "device" {
        return Some(change_device(case, new));
    }
    if field == "frozen" {
        return Some(change_frozen(case, new));
    }
    if fluidcraft_case::numerics::FIELDS.contains(&field) {
        if let Some(why) = case.numerics_refused() {
            return Some(Err(why.into()));
        }
        let v = match new.map(|v| numerics_number(field, v)).transpose() {
            Ok(v) => v,
            Err(e) => return Some(Err(e)),
        };
        return Some(case.solver.numerics.set(field, v));
    }
    if field != "collision" {
        return Some(Err(format!("the solver has no automatic value \"{field}\" (it has: {})", solver_fields())));
    }
    let SolverMethod::Lbm { collision, .. } = &mut case.solver.method else {
        return Some(Err("the collision model belongs to the lattice Boltzmann solver; switch to it first (solver.set)".into()));
    };
    Some(match new {
        Some(v) => {
            let c = match v.as_str().map(|t| t.trim().to_ascii_lowercase()) {
                Some(t) if t == "trt" || t.starts_with("trt ") || t == "d3q19" => Collision::Trt,
                Some(t) if t == "cumulant" || t.starts_with("cumulant") || t == "d3q27" => Collision::Cumulant,
                _ => return Some(Err(format!("{v} is not a collision model: give \"trt\" or \"cumulant\""))),
            };
            *collision = c;
            case.solver.collision_choice = Some(fluidcraft_case::Resolved::user(c));
            Ok(())
        }
        None => {
            if let Some(r) = case.solver.collision_choice.as_mut() {
                r.locked = false;
                r.source = fluidcraft::preflight::auto_collision(0.0).source;
            }
            Ok(())
        }
    })
}

/// A numerics value given as a number or as text ("0.5", "2").
fn numerics_number(field: &str, v: &Value) -> Result<f64, String> {
    use fluidcraft_case::numerics::{FvNumerics, Order};
    // an order by its id or label ("first", "Second order (BDF2)"), or 1 or 2
    if let (Some(_), Value::String(t)) = (FvNumerics::choices(field), v) {
        return Order::parse(t).map(Order::number).ok_or_else(|| format!("\"{t}\" is not an order: first or second"));
    }
    match v {
        Value::Number(x) => Ok(x.as_f64().unwrap_or(f64::NAN)),
        Value::String(t) => t.trim().replace(',', ".").parse::<f64>().map_err(|_| format!("\"{t}\" is not a number")),
        other => Err(format!("{other} is not a number")),
    }
}

/// Pick (`Some("single" | "double")`) or reset (`None`) the solver's precision.
fn change_precision(case: &mut fluidcraft::case::Case, new: Option<&Value>) -> Result<(), String> {
    use fluidcraft::case::Precision;
    match new {
        Some(v) => {
            let p = match v.as_str().map(|t| t.trim().to_ascii_lowercase()) {
                Some(t) if t == "single" || t == "mixed" || t == "f32" || t == "32" || t.starts_with("single ") || t.starts_with("mixed ") => Precision::Single,
                Some(t) if t == "double" || t == "f64" || t == "64" || t.starts_with("double ") => Precision::Double,
                _ => return Err(format!("{v} is not a precision: give \"single\" or \"double\"")),
            };
            match case.solver.precision.as_mut() {
                Some(r) => r.set(p),
                None => case.solver.precision = Some(fluidcraft_case::Resolved::user(p)),
            }
            Ok(())
        }
        None => {
            let mut auto = fluidcraft::preflight::auto_precision(&case.solver.method);
            auto.locked = false;
            case.solver.precision = Some(auto);
            Ok(())
        }
    }
}

// ---- an automated mesh's sizes (they live in the case's mesh object, not in the setup)

/// The fields of an automated mesh's node ("meshes/<name>") for `value.*`, in the order the
/// mesher uses them: the rows of `mesh.plan`.
pub const MESH_FIELDS: [&str; 18] = [
    "mesher", "adaptive_quality", "base_size", "surface_size", "curvature", "proximity", "min_surface_size", "wake", "wake_direction",
    "wake_length", "wake_spread", "wake_size", "growth", "prism_layers", "y_plus", "first_layer", "prism_ratio", "total_thickness",
];

/// The mesh name of a node "meshes/<name>".
pub(crate) fn mesh_of(node: &str) -> Option<&str> {
    let n = node.trim_matches('/');
    n.strip_prefix("meshes/").or_else(|| n.strip_prefix("mesh/")).filter(|m| !m.is_empty())
}

/// The field a name stands for: its key, or another name for it ("layer stretching", "y+").
pub(crate) fn mesh_field(f: &str) -> Option<&'static str> {
    let k = f.trim().to_lowercase().replace('+', "_plus").replace([' ', '-'], "_");
    Some(match k.trim_end_matches('_') {
        "mesher" | "mesh_type" | "mesher_type" | "mesh_kind" | "cell_shape" | "element_type" => "mesher",
        "adaptive_quality" | "adaptive_mesh_quality" => "adaptive_quality",
        "base_size" | "base" | "base_cell_size" => "base_size",
        "surface_size" | "surface_cell_size" | "target_surface_size" => "surface_size",
        "curvature" | "curvature_refinement" | "points_per_circle" | "surface_curvature" | "curvature_points" => "curvature",
        "proximity" | "gap" | "gap_refinement" | "cells_per_gap" | "surface_proximity" | "points_in_a_gap" => "proximity",
        "min_surface_size" | "minimum_surface_size" | "min_surface_cell_size" | "minimum_size" => "min_surface_size",
        "wake_size" | "wake_cell_size" => "wake_size",
        "wake" | "wake_refinement" | "wake_on" => "wake",
        "wake_direction" | "wake_axis" => "wake_direction",
        "wake_length" | "wake_distance" => "wake_length",
        "wake_spread" | "wake_spread_angle" | "spread_angle" | "spread" => "wake_spread",
        "growth" | "growth_rate" | "volume_growth_rate" => "growth",
        "prism_layers" | "layers" | "prism_layer_count" | "number_of_prism_layers" | "layer_count" => "prism_layers",
        "y_plus" | "y__plus" | "target_y_plus" | "first_layer_y_plus" => "y_plus",
        "first_layer" | "first_layer_thickness" | "first_layer_height" | "first_cell_height" | "near_wall_thickness" | "prism_layer_near_wall_thickness" => "first_layer",
        "prism_ratio" | "prism_layer_ratio" | "layer_ratio" | "stretching" | "layer_stretching" | "prism_layer_stretching" => "prism_ratio",
        "total_thickness" | "prism_layer_total_thickness" | "total_layer_thickness" | "layer_thickness" | "prism_layer_thickness" => "total_thickness",
        _ => return None,
    })
}

/// The base size, prism layer count and other settings of automated mesh `name`, or why the
/// node has no values: it is another kind of mesh, or a lifeboat drop's, which its region's sea
/// mesh plan sizes.
fn automated<'a>(case: &'a fluidcraft::case::Case, name: &str) -> Result<(f64, usize, &'a fluidcraft::case::AutoMeshControls), String> {
    use fluidcraft::case::{MeshKind, PolySource};
    let m = case.meshes.by_name(name).ok_or_else(|| format!("there is no mesh \"{name}\""))?;
    let MeshKind::Polyhedral { source: PolySource::Automated { base_size, prism_layers, controls, .. } } = &m.kind else {
        return Err(format!("mesh \"{name}\" is a {}: only an automated mesh has these values (object.set changes its settings)", m.kind.describe()));
    };
    let mut c = case.clone();
    c.sync_setup();
    if c.meshes_from_sea_plan() {
        return Err("this case's automated mesh is made from its region's sea mesh plan: its sizes are values of the region (value.list lists them)".into());
    }
    Ok((*base_size, *prism_layers, controls))
}

/// The rows of automated mesh `name`: every size of its plan with why it is what it is. Without
/// a plan (no part yet) the values you set, and the others as automatic, to be worked out.
pub(crate) fn mesh_values(case: &fluidcraft::case::Case, name: &str) -> Result<Vec<Value>, String> {
    let (base_size, prism_layers, c) = automated(case, name)?;
    let node = format!("meshes/{name}");
    match crate::automesh::automated_case(case, Some(name)).and_then(|c| crate::fv::automated_plan(&c)) {
        Ok(p) => Ok(crate::automesh::plan_rows(&p)
            .into_iter()
            .map(|r| {
                let value = r.word.as_ref().map_or(json!(r.value), |w| json!(w));
                let mut v = json!({"node": node, "field": r.field, "label": r.label, "value": value, "text": r.text, "auto": r.auto, "locked": !r.auto, "source": r.source, "explain": r.explain});
                if let Some(pc) = r.percent_of_base {
                    v["percent_of_base"] = json!(pc);
                    v["relative"] = json!(r.relative);
                }
                v
            })
            .collect()),
        Err(e) => {
            // what you set, as you set it; the rest is worked out once there is a plan
            let len = |l: Option<fluidcraft::case::MeshLength>| l.map(|l| json!(l));
            let w = c.wake;
            let set: [(&str, Option<Value>); MESH_FIELDS.len()] = [
                ("mesher", (!c.mesher.is_default()).then(|| json!(c.mesher.word()))),
                ("adaptive_quality", c.adaptive_quality.then(|| json!("on"))),
                ("base_size", (base_size > 0.0).then(|| json!(base_size))),
                ("surface_size", len(c.surface_size)),
                ("curvature", c.curvature.map(|v| json!(v))),
                ("proximity", c.proximity.map(|v| json!(v))),
                ("min_surface_size", len(c.min_surface_size)),
                ("wake", w.off.then(|| json!("off"))),
                ("wake_direction", w.direction.map(|d| json!(d))),
                ("wake_length", w.length.map(|v| json!(v))),
                ("wake_spread", w.spread_angle.map(|v| json!(v))),
                ("wake_size", len(c.wake_size)),
                ("growth", c.growth.map(|g| json!(g))),
                ("prism_layers", if c.no_prism_layers { Some(json!(0)) } else { (prism_layers > 0).then(|| json!(prism_layers)) }),
                ("y_plus", c.y_plus.map(|v| json!(v))),
                ("first_layer", c.first_layer.map(|v| json!(v))),
                ("prism_ratio", c.prism_ratio.map(|v| json!(v))),
                ("total_thickness", len(c.total_thickness)),
            ];
            Ok(set
                .into_iter()
                .map(|(field, v)| match v {
                    Some(v) => json!({"node": node, "field": field, "value": v, "auto": false, "locked": true, "source": {"kind": "user"}, "explain": format!("{field} = {v} was set by you; reset it to let FluidCraft choose.")}),
                    None => json!({"node": node, "field": field, "value": null, "auto": true, "locked": false, "explain": format!("{field} is automatic; FluidCraft works it out when it can plan the mesh: {e}")}),
                })
                .collect())
        }
    }
}

/// The automated and imported meshes' values as `value.list` rows (with `changed_only`, the
/// ones you set). Each plan reads the part, so this costs a little more than the other rows.
pub fn mesh_rows(case: &fluidcraft::case::Case, changed_only: bool) -> Vec<Value> {
    let names: Vec<String> = case.meshes.iter().filter(|m| automated(case, &m.name).is_ok()).map(|m| m.name.clone()).collect();
    let files = case.meshes.iter().filter(|m| imported(case, &m.name).is_some()).flat_map(|m| file_values(case, &m.name));
    names.iter().filter_map(|n| mesh_values(case, n).ok()).flatten().chain(files).filter(|r| !changed_only || r["auto"] == false).collect()
}

/// `Some` when `node` is a mesh: the value of `field` with why it is what it is, or why not.
pub fn mesh_get(case: &fluidcraft::case::Case, node: &str, field: &str) -> Option<Result<Value, String>> {
    let name = mesh_of(node)?;
    if imported(case, name).is_some() {
        return Some(file_get(case, name, field));
    }
    let Some(key) = mesh_field(field) else {
        return Some(Err(format!("an automated mesh has no value \"{field}\" (it has: {})", MESH_FIELDS.join(", "))));
    };
    Some(mesh_values(case, name).and_then(|rows| rows.into_iter().find(|r| r["field"] == key).ok_or_else(|| format!("{node} has no value \"{key}\""))))
}

/// A length typed or given: a number of metres, text with a unit ("12 mm"), or, when `share`
/// allows it, a percent of the base size ("5 %") or `{"percent_of_base": 5}`.
pub(crate) fn mesh_length(v: &Value, share: bool) -> Result<fluidcraft::case::MeshLength, String> {
    use fluidcraft::case::MeshLength;
    let l = match v {
        Value::Number(x) => MeshLength::Metres(x.as_f64().unwrap_or(f64::NAN)),
        Value::String(t) if t.contains('%') => {
            let n = t.split('%').next().unwrap_or("").trim().replace(',', ".");
            MeshLength::PercentOfBase(n.parse::<f64>().map_err(|_| format!("\"{t}\" is not a percent of the base size"))?)
        }
        Value::String(t) => MeshLength::Metres(match t.trim().parse::<f64>() {
            Ok(x) => x,
            Err(_) => Quantity::parse_as(t, Dim::LENGTH)?,
        }),
        other => serde_json::from_value(other.clone()).map_err(|_| format!("{other} is not a length: give metres, \"12 mm\" or \"5 %\""))?,
    };
    if !share && matches!(l, MeshLength::PercentOfBase(_)) {
        return Err("give it as a length (\"0.1 mm\"), not as a share of the base size".into());
    }
    if let Some(p) = l.problem() {
        return Err(p);
    }
    Ok(l)
}

/// An angle in degrees given as a number or as text ("10", "10°", "10 deg").
fn degrees(v: &Value) -> Result<f64, String> {
    match v {
        Value::String(t) => {
            let n = t.trim().trim_end_matches("degrees").trim_end_matches("deg").trim_end_matches('°').trim().replace(',', ".");
            n.parse::<f64>().map_err(|_| format!("\"{t}\" is not an angle: give degrees (\"10\" or \"10°\")"))
        }
        other => mesh_number(other),
    }
}

/// A plain number given as a number or as text.
fn mesh_number(v: &Value) -> Result<f64, String> {
    match v {
        Value::Number(x) => Ok(x.as_f64().unwrap_or(f64::NAN)),
        Value::String(t) => t.trim().replace(',', ".").parse::<f64>().map_err(|_| format!("\"{t}\" is not a number")),
        other => Err(format!("{other} is not a number")),
    }
}

/// A number, or "off" for 0.
fn number_or_off(v: &Value) -> Result<f64, String> {
    match v {
        Value::Bool(false) => Ok(0.0),
        Value::String(t) if ["off", "no", "false", "none"].contains(&t.trim().to_lowercase().as_str()) => Ok(0.0),
        v => mesh_number(v),
    }
}

/// Set (`Some`) or hand back (`None`) one value of an automated mesh. `None` when `node` is not
/// a mesh; otherwise what else changed with it, as notes.
pub fn mesh_change(case: &mut fluidcraft::case::Case, node: &str, field: &str, new: Option<&Value>) -> Option<Result<Vec<String>, String>> {
    use fluidcraft::case::{MeshKind, MeshLength, PolySource};
    use fluidcraft_case::setup::AxisDirection;
    let name = mesh_of(node)?.to_string();
    if imported(case, &name).is_some() {
        return Some(file_change(case, &name, field, new));
    }
    let Some(key) = mesh_field(field) else {
        return Some(Err(format!("an automated mesh has no value \"{field}\" (it has: {})", MESH_FIELDS.join(", "))));
    };
    if let Err(e) = automated(case, &name) {
        return Some(Err(e));
    }
    let i = case.meshes.find(&name)?;
    let Some(MeshKind::Polyhedral { source: PolySource::Automated { base_size, prism_layers, controls, .. } }) = case.meshes.get_mut(i).map(|m| &mut m.kind) else {
        return None;
    };
    let mut next = controls.clone();
    let (mut base, mut layers) = (*base_size, *prism_layers);
    let mut notes = vec![];
    let r = (|| -> Result<(), String> {
        match (key, new) {
            ("base_size", Some(v)) => {
                base = mesh_length(v, false)?.metres(0.0);
            }
            ("base_size", None) => base = 0.0,
            ("mesher", None) => next.mesher = Default::default(),
            ("mesher", Some(v)) => {
                let t = v.as_str().unwrap_or_default();
                next.mesher = fluidcraft::case::Mesher::parse(t).ok_or_else(|| format!("{v} is not a mesher: give \"trimmed\", \"tet\", \"polyhedral\" or \"advancing_layers\""))?;
                if next.adaptive_quality && next.mesher != fluidcraft::case::Mesher::Trimmed {
                    next.adaptive_quality = false;
                    notes.push("Adaptive mesh quality was switched off because it requires the trimmed mesher.".into());
                }
            }
            ("adaptive_quality", None) => next.adaptive_quality = false,
            ("adaptive_quality", Some(Value::Bool(on))) => next.adaptive_quality = *on,
            ("adaptive_quality", Some(v)) => {
                next.adaptive_quality = match v.as_str().unwrap_or_default().trim().to_ascii_lowercase().as_str() {
                    "on" | "true" => true,
                    "off" | "false" => false,
                    _ => return Err("Set adaptive_quality to true or false.".into()),
                };
            }
            ("prism_layers", Some(v)) => {
                let n = mesh_number(v)?;
                if !((0.0..=50.0).contains(&n) && n.fract() == 0.0) {
                    return Err("give a whole number of prism layers from 0 (none) to 50".into());
                }
                layers = n as usize;
                next.no_prism_layers = layers == 0;
            }
            ("prism_layers", None) => {
                layers = 0;
                next.no_prism_layers = false;
            }
            ("surface_size", v) => next.surface_size = v.map(|v| mesh_length(v, true)).transpose()?,
            ("min_surface_size", v) => next.min_surface_size = v.map(|v| mesh_length(v, true)).transpose()?,
            ("curvature", v) => next.curvature = v.map(number_or_off).transpose()?,
            ("proximity", v) => next.proximity = v.map(number_or_off).transpose()?,
            ("wake_size", v) => next.wake_size = v.map(|v| mesh_length(v, true)).transpose()?,
            ("wake", v) => {
                next.wake.off = match v.map(|v| v.as_str().map(|t| t.trim().to_lowercase()).or_else(|| v.as_bool().map(|b| if b { "on".into() } else { "off".into() }))) {
                    None => false,
                    Some(Some(t)) if ["on", "yes", "true", "auto"].contains(&t.as_str()) => false,
                    Some(Some(t)) if ["off", "no", "false", "none"].contains(&t.as_str()) => true,
                    _ => return Err(format!("{} is not on or off: give \"on\" or \"off\"", v.map_or(Value::Null, Clone::clone))),
                };
            }
            ("wake_direction", v) => {
                next.wake.direction = match v {
                    None => None,
                    Some(v) => {
                        let t = v.as_str().unwrap_or_default();
                        Some(AxisDirection::parse(t).ok_or_else(|| format!("{v} is not a direction: give +x, -x, +y, -y, +z or -z"))?)
                    }
                };
                if next.wake.direction.is_some() && next.wake.off {
                    next.wake.off = false;
                    notes.push("the wake refinement is on again".to_string());
                }
            }
            ("wake_length", v) => {
                next.wake.length = v.map(mesh_number).transpose()?;
                if next.wake.length.is_some() && next.wake.off {
                    next.wake.off = false;
                    notes.push("the wake refinement is on again".to_string());
                }
            }
            ("wake_spread", v) => {
                next.wake.spread_angle = v.map(degrees).transpose()?;
                if next.wake.spread_angle.is_some() && next.wake.off {
                    next.wake.off = false;
                    notes.push("the wake refinement is on again".to_string());
                }
            }
            ("total_thickness", v) => next.total_thickness = v.map(|v| mesh_length(v, true)).transpose()?,
            ("growth", v) => next.growth = v.map(mesh_number).transpose()?,
            ("prism_ratio", v) => next.prism_ratio = v.map(mesh_number).transpose()?,
            ("y_plus", v) => {
                next.y_plus = v.map(mesh_number).transpose()?;
                if next.y_plus.is_some() && next.first_layer.take().is_some() {
                    notes.push("the first layer thickness you had set is automatic again: it follows the y+ now".to_string());
                }
            }
            ("first_layer", v) => {
                next.first_layer = v.map(|v| mesh_length(v, false).map(|l| l.metres(0.0))).transpose()?;
                if next.first_layer.is_some() && next.y_plus.take().is_some() {
                    notes.push("the y+ you had set is automatic again: it follows the first layer thickness now".to_string());
                }
            }
            _ => unreachable!("every field of MESH_FIELDS is handled"),
        }
        if let Some(p) = next.problem() {
            return Err(p);
        }
        if !(base.is_finite() && base >= 0.0) || (key == "base_size" && new.is_some() && base <= 0.0) {
            return Err("the base size must be above 0 m (value.reset lets FluidCraft choose it)".into());
        }
        Ok(())
    })();
    if let Err(e) = r {
        return Some(Err(e));
    }
    // a size given as a share of the base size follows it: say so when the base size moves
    if key == "base_size" {
        let shares = [("surface cell size", next.surface_size), ("wake cell size", next.wake_size), ("prism layer total thickness", next.total_thickness)];
        let follow: Vec<&str> = shares.iter().filter(|(_, s)| matches!(s, Some(MeshLength::PercentOfBase(_)))).map(|(n, _)| *n).collect();
        if !follow.is_empty() {
            notes.push(format!("the {} you set as a share of the base size follow{} it", follow.join(" and "), if follow.len() == 1 { "s" } else { "" }));
        }
    }
    *base_size = base;
    *prism_layers = layers;
    *controls = next;
    Some(Ok(notes))
}

// ---- values of the case's objects that follow a rule of FluidCraft's until you set them: a
// region's domain sides, a coefficient's reference values, the settings of stopping criteria
// FluidCraft suggests (value.list rows, which value.set and value.reset take too)

/// The fields of a region's domain, one per side: "domain.x_min" is the free length towards −X.
pub const DOMAIN_FIELDS: [&str; 6] = ["domain.x_min", "domain.x_max", "domain.y_min", "domain.y_max", "domain.z_min", "domain.z_max"];

/// A row of `value.list`: `auto` when FluidCraft's rule gives the value, `locked` when you set it
/// (`keep`: false when the value is only FluidCraft's suggestion, which value.set cannot keep as
/// yours unchanged), with its unit and why it is what it is.
fn row(node: &str, field: &str, value: Value, unit: &str, auto: bool, keep: bool, explain: String) -> Value {
    let mut r = json!({"node": node, "field": field, "value": value, "unit": unit, "auto": auto, "locked": !auto, "explain": explain});
    if !keep {
        r["keep"] = json!(false);
    }
    r
}

/// A number given as a number, or as text in `unit` (`dim`) or with a unit of its own.
fn number_in(v: &Value, dim: Dim) -> Result<f64, String> {
    let x = match v {
        Value::Number(x) => x.as_f64().unwrap_or(f64::NAN),
        Value::String(t) => match t.trim().replace(',', ".").parse::<f64>() {
            Ok(x) => x,
            Err(_) if dim != Dim::NONE => Quantity::parse_as(t, dim)?,
            Err(_) => return Err(format!("\"{t}\" is not a number")),
        },
        other => return Err(format!("{other} is not a number")),
    };
    if x.is_finite() {
        Ok(x)
    } else {
        Err(format!("{v} is not a number"))
    }
}

/// The rule an automatic domain follows, for the solver the case runs.
fn domain_rule(case: &fluidcraft::case::Case) -> &'static str {
    if case.solver.method.is_fv() {
        "the finite-volume mesh's own: 6 part lengths towards +X, and 2 to the other sides, or as much more as a blunt part needs for them to raise its drag by at most 6 %"
    } else {
        "the lattice Boltzmann tunnel's own: 2 frontal sizes towards −X, 5 towards +X, 1.5 towards ±Y and ±Z"
    }
}

/// The domain of region `r` with the lengths the solver takes around the parts, to six digits.
fn shown_domain(case: &fluidcraft::case::Case, r: &fluidcraft_case::setup::Region) -> fluidcraft_case::setup::Domain {
    if !r.domain.automatic {
        return r.domain.clone();
    }
    let size = crate::session::case_part_geometry(case).map(|g| [0, 1, 2].map(|k| g.hi[k] - g.lo[k]));
    let d = case.shown_domain(r, size);
    let [x_min, x_max, y_min, y_max, z_min, z_max] = d.sides().map(|v| (1e6 * v).round() / 1e6);
    fluidcraft_case::setup::Domain { x_min, x_max, y_min, y_max, z_min, z_max, ..d }
}

/// The free lengths of region `r`'s domain in words, "−X 2, +X 6, ±Y 2, ±Z 2 part lengths", and where they come from.
pub(crate) fn domain_free_lengths(case: &fluidcraft::case::Case, r: &fluidcraft_case::setup::Region) -> (String, fluidcraft_case::Source) {
    use fluidcraft_case::setup::{DomainUnit, AXIS_SIDES};
    let d = shown_domain(case, r);
    let s = d.sides();
    let (k, unit) = match d.unit {
        DomainUnit::PartLengths => (1.0, "part lengths"),
        DomainUnit::Metres => fluidcraft_case::units::shown(1.0, "m"),
    };
    let mut told = vec![];
    for (i, axis) in [(0, "±X"), (2, "±Y"), (4, "±Z")] {
        let say = |side: &str, v: f64| format!("{side} {}", crate::labels::num(v * k));
        match s[i] == s[i + 1] {
            true => told.push(say(axis, s[i])),
            false => told.extend([say(AXIS_SIDES[i], s[i]), say(AXIS_SIDES[i + 1], s[i + 1])]),
        }
    }
    let source = match r.domain.automatic {
        true => fluidcraft_case::Resolved::auto((), "domain", domain_rule(case), vec![]).source,
        false => fluidcraft_case::Source::User,
    };
    (format!("{} {unit}", told.join(", ")), source)
}

/// The six sides of each region's domain (not of a region a sea mesh plan sizes, nor of one whose
/// fluid is inside the parts, which has no box around them).
pub fn domain_rows(case: &fluidcraft::case::Case, changed_only: bool) -> Vec<Value> {
    use fluidcraft_case::setup::{DomainUnit, AXIS_SIDES};
    let mut out = vec![];
    for r in case.setup.regions.iter().filter(|r| r.sea_mesh.is_none() && !r.domain.is_inside()) {
        let d = shown_domain(case, r);
        let unit = match d.unit {
            DomainUnit::PartLengths => "part lengths",
            DomainUnit::Metres => "m",
        };
        let node = format!("regions/{}", r.name);
        for (i, field) in DOMAIN_FIELDS.iter().enumerate() {
            let v = d.sides()[i];
            let side = AXIS_SIDES[i];
            let explain = if r.domain.automatic && i == 4 && v == 0.0 {
                format!("The free length towards {side} is 0: the floor is at the part's lowest point (\"Ground at the part's lowest point\"). The other sides are automatic: each solver sizes the domain itself, {}. Set one length to set all six.", domain_rule(case))
            } else if r.domain.automatic {
                format!("The free length towards {side} is automatic: each solver sizes the domain itself, {}. Set one length to set all six.", domain_rule(case))
            } else {
                format!("The free length towards {side}, {v} {unit}, was set by you; reset it to let each solver size the domain again (all six sides).")
            };
            if !changed_only || !r.domain.automatic {
                out.push(row(&node, field, json!(v), unit, r.domain.automatic, true, explain));
            }
        }
    }
    out
}

/// Set (`Some`) or hand back (`None`) one side of a region's domain. `None` when it is not one.
fn domain_change(case: &mut fluidcraft::case::Case, node: &str, field: &str, new: Option<&Value>) -> Option<Result<(), String>> {
    use fluidcraft_case::setup::{Domain, DomainUnit};
    let i = DOMAIN_FIELDS.iter().position(|f| *f == field)?;
    let name = node.trim_matches('/').strip_prefix("regions/")?.to_string();
    let shown = case.setup.regions.by_name(&name).map(|r| shown_domain(case, r));
    let Some((r, shown)) = case.setup.regions.find(&name).and_then(|i| case.setup.regions.get_mut(i)).zip(shown) else {
        return Some(Err(format!("there is no region named \"{name}\"")));
    };
    if r.domain.is_inside() {
        return Some(Err(format!("the fluid of region \"{name}\" is inside the parts: there is no box around them to size")));
    }
    let Some(v) = new else {
        r.domain = Domain::automatic();
        return Some(Ok(()));
    };
    // the others stay as long as they are shown
    let mut d = Domain { automatic: false, ..shown };
    let dim = if d.unit == DomainUnit::Metres { Dim::LENGTH } else { Dim::NONE };
    let x = match number_in(v, dim) {
        Ok(x) if x >= 0.0 => x,
        Ok(_) => return Some(Err("a free length is 0 or more".into())),
        Err(e) => return Some(Err(e)),
    };
    let mut sides = d.sides();
    sides[i] = x;
    [d.x_min, d.x_max, d.y_min, d.y_max, d.z_min, d.z_max] = sides;
    r.domain = d;
    Some(Ok(()))
}

/// The reference values of the coefficient reports: area, length (moment coefficients), speed
/// and density, each automatic unless set, with the values `ctx` gives (none without a part).
pub fn report_rows(case: &fluidcraft::case::Case, ctx: Option<&fluidcraft::case::ReportContext>, changed_only: bool) -> Vec<Value> {
    use fluidcraft::case::{RefArea, ReportKind};
    let mut out = vec![];
    for r in case.reports.iter() {
        let (area, length, speed, density) = match &r.kind {
            ReportKind::ForceCoefficient { reference_area, reference_speed, reference_density, .. } => (reference_area, None, reference_speed, reference_density),
            ReportKind::MomentCoefficient { reference_area, reference_length, reference_speed, reference_density, .. } => (reference_area, Some(reference_length), reference_speed, reference_density),
            _ => continue,
        };
        let used = ctx.and_then(|c| r.reference(c));
        let node = format!("reports/{}", r.name);
        let num = |x: Option<f64>| x.filter(|v| v.is_finite()).map_or(Value::Null, |v| json!(v));
        let shown = |x: Option<f64>, unit: &str| x.filter(|v| v.is_finite()).map_or_else(|| "(import a part to see it)".to_string(), |v| format!("{} {unit}", crate::labels::num(v)));
        // the area: the part's frontal area along X (a 2D section's chord × thickness), a number, or
        // a Frontal area report's
        let section = ctx.is_some_and(|c| c.section);
        let (rule, why) = if section {
            ("the section's chord × the mesh's thickness", "the coefficient is then the section's for any thickness")
        } else {
            ("the part's frontal area along X", "the same rule for every solver")
        };
        let a = match area {
            RefArea::Value(v) => Some(*v),
            _ => used.as_ref().map(|u| u.area),
        };
        let (auto, explain) = match area {
            RefArea::Auto => (true, format!("The reference area A in ½ ρ U² A, {}, is automatic: {rule}, {why}.", shown(a, "m²"))),
            RefArea::Value(v) => (false, format!("The reference area, {}, was set by you; reset it to take {rule} again.", written(*v, "m²", crate::labels::num))),
            RefArea::Report { report } => {
                (false, format!("The reference area comes from the Frontal area report \"{report}\" ({}); reset it to take {rule} again.", shown(a, "m²")))
            }
        };
        let mut rows = vec![row(&node, "reference_area", num(a), "m²", auto, true, explain)];
        let mut optional = |field: &str, set: &Option<f64>, now: Option<f64>, unit: &str, what: &str| {
            let explain = match set {
                None => format!("{}, {}, is automatic: {what}.", upper(field), shown(now, unit)),
                Some(v) => format!("{}, {} {unit}, was set by you; reset it to take {what} again.", upper(field), crate::labels::num(*v)),
            };
            rows.push(row(&node, field, num(set.or(now)), unit, set.is_none(), true, explain));
        };
        if let Some(l) = length {
            optional("reference_length", l, used.as_ref().and_then(|u| u.length), "m", if section { "the section's chord" } else { "the part's larger extent along Y or Z" });
        }
        optional("reference_speed", speed, used.as_ref().map(|u| u.speed), "m/s", "the inlet's speed");
        optional("reference_density", density, used.as_ref().map(|u| u.density), "kg/m³", "the fluid's density");
        out.extend(rows.into_iter().filter(|r| !changed_only || r["auto"] == false));
    }
    out
}

/// "reference_speed" as the start of a sentence: "The reference speed".
fn upper(field: &str) -> String {
    format!("The {}", field.replace('_', " "))
}

/// Set (`Some`) or hand back (`None`) a coefficient's reference value. `None` when it is not one.
fn report_change(case: &mut fluidcraft::case::Case, node: &str, field: &str, new: Option<&Value>) -> Option<Result<(), String>> {
    use fluidcraft::case::{RefArea, ReportKind};
    let dim = match field {
        "reference_area" => Dim::AREA,
        "reference_length" => Dim::LENGTH,
        "reference_speed" => Dim::VELOCITY,
        "reference_density" => Dim::DENSITY,
        _ => return None,
    };
    let name = node.trim_matches('/').strip_prefix("reports/")?.to_string();
    let Some(i) = case.reports.find(&name) else { return Some(Err(format!("there is no report \"{name}\""))) };
    let x = match new.map(|v| number_in(v, dim)).transpose() {
        Ok(Some(x)) if x <= 0.0 => return Some(Err(format!("{} must be above 0", field.replace('_', " ")))),
        Ok(x) => x,
        Err(e) => return Some(Err(e)),
    };
    let r = case.reports.get_mut(i)?;
    let (area, length, speed, density) = match &mut r.kind {
        ReportKind::ForceCoefficient { reference_area, reference_speed, reference_density, .. } => (reference_area, None, reference_speed, reference_density),
        ReportKind::MomentCoefficient { reference_area, reference_length, reference_speed, reference_density, .. } => (reference_area, Some(reference_length), reference_speed, reference_density),
        _ => return Some(Err(format!("report \"{name}\" is not a coefficient: it has no reference values"))),
    };
    match field {
        "reference_area" => *area = x.map_or(RefArea::Auto, RefArea::Value),
        "reference_length" => match length {
            Some(l) => *l = x,
            None => return Some(Err(format!("report \"{name}\" is a force coefficient: only a moment coefficient has a reference length"))),
        },
        "reference_speed" => *speed = x,
        _ => *density = x,
    }
    Some(Ok(()))
}

/// The settings of stopping criteria that FluidCraft suggests: Stop when converged's tolerance,
/// window and start for the run the case makes (`pass_time`: its flow-through time, s), and
/// the residual limits and inner iterations of a finite-volume run. Each is automatic while it
/// is FluidCraft's suggestion; value.reset puts the suggestion back.
pub fn stop_rows(case: &fluidcraft::case::Case, pass_time: Option<f64>, changed_only: bool) -> Vec<Value> {
    use fluidcraft::case::{converged_default, StopKind, INNER_RESIDUAL_LIMIT, MAX_INNER_ITERATIONS, RESIDUAL_LIMIT};
    use fluidcraft::preflight::Level;
    let run = case.solver.method.run_kind();
    let steady = run == fluidcraft::case::RunKind::Steady;
    let mut out = vec![];
    for c in case.stopping.iter() {
        let node = format!("stopping/{}", c.name);
        let mut push = |field: &str, v: f64, default: f64, unit: &str, rule: String| {
            let auto = (v - default).abs() <= 1e-12 * default.abs().max(1e-300);
            let explain = if auto { format!("{} is FluidCraft's suggestion: {rule}.", crate::labels::num(v)) } else { format!("{} was set by you; reset it to take FluidCraft's suggestion, {}: {rule}.", crate::labels::num(v), crate::labels::num(default)) };
            if !changed_only || !auto {
                out.push(row(&node, field, json!(v), unit, auto, false, explain));
            }
        };
        match &c.kind {
            StopKind::Asymptotic { report, window, tolerance, start, basis, .. } => {
                let StopKind::Asymptotic { window: w, tolerance: t, start: s, basis: b, .. } = converged_default(report, run, pass_time) else { continue };
                let rule = if steady {
                    "a steady run's report settles within 0.2 % over 100 iterations, judged from iteration 200".to_string()
                } else {
                    "a report of a run in time settles within 1 % over half a flow-through, judged from the end of the first one".to_string()
                };
                // the case's fidelity has a say of its own in how closely its answer settles (at
                // Standard a criterion as FluidCraft suggests it for any case is no setting of yours)
                match fluidcraft::preflight::level_of_criterion(case, c).filter(|l| *l != Level::Standard || *tolerance != t) {
                    Some(l) => {
                        let within = l.settles_within();
                        push(
                            "tolerance",
                            *tolerance,
                            within,
                            "",
                            format!("at {} a steady run's report settles within {} % over 100 iterations, judged from iteration 200", l.label(), within * 100.0),
                        );
                    }
                    None => push("tolerance", *tolerance, t, "", rule.clone()),
                }
                // a window or start over another count than the suggestion's is yours
                let (w, s) = if *basis == b { (w, s) } else { (f64::NAN, f64::NAN) };
                push("window", *window, w, basis.unit(), rule.clone());
                push("start", *start, s, basis.unit(), rule);
            }
            StopKind::Residual { below, .. } => push("below", *below, RESIDUAL_LIMIT, "", "a steady finite-volume run stops when every residual is below 1e-5".into()),
            StopKind::InnerResiduals { below } => push("below", *below, INNER_RESIDUAL_LIMIT, "", "each time step of a finite-volume run in time iterates until its residuals are below 1e-5".into()),
            StopKind::MaxInnerIterations { iterations } => push("iterations", *iterations as f64, MAX_INNER_ITERATIONS as f64, "iterations", "each time step of a finite-volume run in time takes at most 20 inner iterations".into()),
            _ => {}
        }
    }
    out
}

/// Set (`Some`) or put back FluidCraft's suggestion (`None`) for a setting of a stopping
/// criterion. `None` when it is not one.
fn stop_change(case: &mut fluidcraft::case::Case, pass_time: Option<f64>, node: &str, field: &str, new: Option<&Value>) -> Option<Result<(), String>> {
    use fluidcraft::case::{converged_default, StopKind, INNER_RESIDUAL_LIMIT, MAX_INNER_ITERATIONS, RESIDUAL_LIMIT};
    let name = node.trim_matches('/').strip_prefix("stopping/")?.to_string();
    let run = case.solver.method.run_kind();
    let Some(i) = case.stopping.find(&name) else { return Some(Err(format!("there is no stopping criterion \"{name}\""))) };
    let x = match new.map(|v| number_in(v, Dim::NONE)).transpose() {
        Ok(Some(x)) if x <= 0.0 && field != "start" => return Some(Err(format!("{field} must be above 0"))),
        Ok(Some(x)) if x < 0.0 => return Some(Err("start must be 0 or more".into())),
        Ok(x) => x,
        Err(e) => return Some(Err(e)),
    };
    let level = case.stopping.get(i).and_then(|c| fluidcraft::preflight::level_of_criterion(case, c));
    let c = case.stopping.get_mut(i)?;
    let r = match (&mut c.kind, field) {
        (StopKind::Asymptotic { report, window, tolerance, start, basis, .. }, "tolerance" | "window" | "start") => {
            let StopKind::Asymptotic { window: w, tolerance: t, start: s, basis: b, .. } = converged_default(report, run, pass_time) else { return None };
            match field {
                "tolerance" => *tolerance = x.unwrap_or(level.map_or(t, |l| l.settles_within())),
                // the suggestion's window and start count what it counts
                _ if x.is_none() && *basis != b => {
                    (*window, *start, *basis) = (w, s, b);
                }
                "window" => *window = x.unwrap_or(w),
                _ => *start = x.unwrap_or(s),
            }
            Ok(())
        }
        (StopKind::Residual { below, .. }, "below") => {
            *below = x.unwrap_or(RESIDUAL_LIMIT);
            Ok(())
        }
        (StopKind::InnerResiduals { below }, "below") => {
            *below = x.unwrap_or(INNER_RESIDUAL_LIMIT);
            Ok(())
        }
        (StopKind::MaxInnerIterations { iterations }, "iterations") => match x {
            Some(n) if n.fract() != 0.0 => Err("give a whole number of inner iterations".to_string()),
            Some(n) => {
                *iterations = n as usize;
                Ok(())
            }
            None => {
                *iterations = MAX_INNER_ITERATIONS;
                Ok(())
            }
        },
        _ => Err(format!("stopping criterion \"{name}\" has no value \"{field}\" FluidCraft suggests (value.list lists them)")),
    };
    Some(r)
}

/// The rows of `value.list` for the case's objects: domain sides, reference values, stopping
/// criteria (see [`domain_rows`], [`report_rows`], [`stop_rows`]).
pub fn case_rows(case: &fluidcraft::case::Case, ctx: Option<&fluidcraft::case::ReportContext>, pass_time: Option<f64>, changed_only: bool) -> Vec<Value> {
    let mut v = domain_rows(case, changed_only);
    v.extend(report_rows(case, ctx, changed_only));
    v.extend(stop_rows(case, pass_time, changed_only));
    v
}

/// `Some` when `node`/`field` is one of the case's values above: its row, or why there is none.
pub fn case_get(case: &fluidcraft::case::Case, ctx: Option<&fluidcraft::case::ReportContext>, pass_time: Option<f64>, node: &str, field: &str) -> Option<Result<Value, String>> {
    let n = node.trim_matches('/');
    let ours = (n.starts_with("regions/") && DOMAIN_FIELDS.contains(&field)) || n.starts_with("reports/") || n.starts_with("stopping/");
    if !ours {
        return None;
    }
    match (n.split_once('/').map_or("", |(_, o)| o), n) {
        (o, _) if n.starts_with("reports/") && case.reports.find(o).is_none() => return Some(Err(format!("there is no report \"{o}\""))),
        (o, _) if n.starts_with("stopping/") && case.stopping.find(o).is_none() => return Some(Err(format!("there is no stopping criterion \"{o}\""))),
        _ => {}
    }
    let rows = case_rows(case, ctx, pass_time, false);
    let found = rows.into_iter().find(|r| r["node"] == n && r["field"] == field);
    match (found, n.starts_with("regions/")) {
        (Some(r), _) => Some(Ok(r)),
        // a region's other fields are the setup's
        (None, true) => None,
        (None, false) => Some(Err(format!("{n} has no value \"{field}\" that FluidCraft sets (value.list lists them)"))),
    }
}

/// Set (`Some`) or hand back (`None`) one of the case's values above. `None` when `node`/`field`
/// is not one of them.
pub fn case_change(case: &mut fluidcraft::case::Case, pass_time: Option<f64>, node: &str, field: &str, new: Option<&Value>) -> Option<Result<(), String>> {
    domain_change(case, node, field, new).or_else(|| report_change(case, node, field, new)).or_else(|| stop_change(case, pass_time, node, field, new))
}

// ---- an imported mesh's file, the unit of its coordinates and a 2D mesh's thickness

/// The fields of an imported mesh's node ("meshes/<name>"): the file, the unit its coordinates
/// are in (STAR-CCM+'s Scale Mesh, Fluent's "Mesh Was Created In") and how thick a 2D mesh is
/// made.
pub const FILE_FIELDS: [&str; 3] = ["file", "unit", "thickness_2d"];

/// The field of an imported mesh a name stands for.
pub(crate) fn file_field(f: &str) -> Option<&'static str> {
    let k = f.trim().to_lowercase().replace([' ', '-'], "_");
    Some(match k.as_str() {
        "file" | "path" | "mesh_file" => "file",
        "unit" | "units" | "mesh_unit" | "length_unit" | "mesh_was_created_in" => "unit",
        "thickness_2d" | "2d_thickness" | "thickness" | "two_d_thickness" => "thickness_2d",
        _ => return None,
    })
}

/// The file, unit and 2D thickness of mesh `name` when it is an imported one.
fn imported<'a>(case: &'a fluidcraft::case::Case, name: &str) -> Option<(&'a std::path::Path, fluidcraft::parts::LengthUnit, Option<f64>)> {
    use fluidcraft::case::{MeshKind, PolySource};
    match &case.meshes.by_name(name)?.kind {
        MeshKind::Polyhedral { source: PolySource::File { path, unit, thickness_2d, .. } } => Some((path.as_path(), *unit, *thickness_2d)),
        _ => None,
    }
}

/// The rows of imported mesh `name`.
fn file_values(case: &fluidcraft::case::Case, name: &str) -> Vec<Value> {
    use fluidcraft::parts::LengthUnit;
    let Some((path, unit, thickness)) = imported(case, name) else { return vec![] };
    let node = format!("meshes/{name}");
    let shown = path.file_name().map_or_else(|| path.display().to_string(), |n| n.to_string_lossy().into_owned());
    let unit_why = if unit == LengthUnit::M {
        "The file's coordinates are read as metres, the default. Set the unit the mesh was made in when it is another (mm, cm, µm, in, ft): its coordinates are multiplied to give metres.".to_string()
    } else {
        format!("The file's coordinates are in {}: each is multiplied by {} to give metres. value.reset reads them as metres again.", unit.label(), unit.metres())
    };
    let t = thickness.unwrap_or(fluidcraft::case::THICKNESS_2D);
    let thickness_why = match thickness {
        Some(_) => format!("A 2D mesh is made one cell {} thick along Z, with empty front and back faces; set by you (value.reset makes it {} again). A 3D mesh does not use it.", crate::automesh::length(t), crate::automesh::length(fluidcraft::case::THICKNESS_2D)),
        None => format!("A 2D mesh is made one cell {} thick along Z, with empty front and back faces. A 3D mesh does not use it.", crate::automesh::length(t)),
    };
    vec![
        json!({"node": node, "field": "file", "label": "File", "value": path, "text": shown, "auto": false, "locked": true, "explain": format!("The mesh is read from {} when it is generated or a run needs it.", path.display())}),
        json!({"node": node, "field": "unit", "label": "Mesh unit", "value": unit.label(), "text": unit.label(), "auto": unit == LengthUnit::M, "locked": unit != LengthUnit::M, "explain": unit_why}),
        json!({"node": node, "field": "thickness_2d", "label": "2D thickness", "value": t, "text": crate::automesh::length(t), "auto": thickness.is_none(), "locked": thickness.is_some(), "explain": thickness_why}),
    ]
}

/// The value of `field` of imported mesh `name`, or why there is none.
fn file_get(case: &fluidcraft::case::Case, name: &str, field: &str) -> Result<Value, String> {
    let key = file_field(field).ok_or_else(|| format!("an imported mesh has no value \"{field}\" (it has: {})", FILE_FIELDS.join(", ")))?;
    file_values(case, name).into_iter().find(|r| r["field"] == key).ok_or_else(|| format!("meshes/{name} has no value \"{key}\""))
}

/// Set (`Some`) or hand back (`None`) the file, the unit or the 2D thickness of imported mesh
/// `name`. Another file is read at once, and its surfaces no boundary takes get one each as on
/// import: the notes name them.
fn file_change(case: &mut fluidcraft::case::Case, name: &str, field: &str, new: Option<&Value>) -> Result<Vec<String>, String> {
    use fluidcraft::case::{MeshKind, PolySource};
    use fluidcraft::parts::LengthUnit;
    let key = file_field(field).ok_or_else(|| format!("an imported mesh has no value \"{field}\" (it has: {})", FILE_FIELDS.join(", ")))?;
    let i = case.meshes.find(name).ok_or_else(|| format!("there is no mesh \"{name}\""))?;
    let Some(MeshKind::Polyhedral { source: PolySource::File { path, unit, thickness_2d, .. } }) = case.meshes.get_mut(i).map(|m| &mut m.kind) else {
        return Err(format!("mesh \"{name}\" is not an imported mesh"));
    };
    match (key, new) {
        ("file", Some(Value::String(p))) if !p.trim().is_empty() => {
            let p = std::path::PathBuf::from(p.trim());
            if !p.exists() {
                return Err(format!("there is no file or folder {}", p.display()));
            }
            // read now: a file that cannot be read changes nothing, and its surfaces get
            // boundaries as on import
            let m = fluidcraft::model::poly_mesh(&PolySource::File { path: p.clone(), unit: *unit, thickness_2d: *thickness_2d, surfaces: vec![] }, None, None)?;
            *path = p;
            let surfaces = crate::meshimport::surfaces_of(&m, *unit);
            let (before, was) = (case.clone(), case.before_the_mesh_changes());
            crate::meshimport::keep_surfaces(case, name, surfaces.clone());
            let added = crate::meshimport::map_surfaces(case, &surfaces).into_iter().filter(|r| r["added"] == true);
            let text = |r: &Value, k: &str| r[k].as_str().unwrap_or("").to_string();
            let mut notes: Vec<String> = added
                .map(|r| format!("surface \"{}\" got boundary \"{}\" ({}, from its name)", text(&r, "surface"), text(&r, "boundary"), text(&r, "type").replace('_', " ")))
                .collect();
            if case.solver.mesh == name {
                case.follow_the_mesh(was);
                notes.extend(case.followed_the_mesh(&before));
            }
            return Ok(notes);
        }
        ("file", Some(v)) => return Err(format!("{v} is not a file: give the mesh file's path")),
        ("file", None) => return Err("an imported mesh is read from its file: give another file instead (value.set)".into()),
        ("unit", Some(v)) => {
            let t = v.as_str().ok_or_else(|| format!("{v} is not a unit: give m, cm, mm, µm, in or ft"))?;
            *unit = LengthUnit::parse(t).ok_or_else(|| format!("\"{t}\" is not a unit: give m, cm, mm, µm, in or ft"))?;
        }
        ("unit", None) => *unit = LengthUnit::M,
        ("thickness_2d", Some(v)) => {
            let t = mesh_length(v, false)?.metres(0.0);
            if !(t > 0.0 && t.is_finite()) {
                return Err("the 2D thickness must be above 0 m".into());
            }
            *thickness_2d = Some(t);
        }
        ("thickness_2d", None) => *thickness_2d = None,
        _ => unreachable!("every field of FILE_FIELDS is handled"),
    }
    Ok(vec![])
}
