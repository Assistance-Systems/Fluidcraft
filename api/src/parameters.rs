// SPDX-License-Identifier: AGPL-3.0-or-later
//! Global parameters and bound values as commands: `parameter.add`, `parameter.set`,
//! `parameter.list`, `value.bind` and `value.unbind` (renaming, copying and deleting a
//! parameter are `object.rename`, `object.duplicate` and `object.delete` with kind
//! `parameter`). After every command [`settle`] writes the bound numbers, so undo, redo and the
//! journal see the parameters and the numbers change together.

use crate::commands::{ApiError, Output};
use crate::session::Session;
use fluidcraft::bindings::show_in;
use fluidcraft::case::{node_path, Case, Kind};
use fluidcraft_case::params::{self, describe_dim, Binding, ParamError, Parameter, Problem, Values};
use schemars::JsonSchema;
use serde::Deserialize;
use serde_json::{json, Value};

fn bad(m: impl Into<String>) -> ApiError {
    ApiError { code: "bad_params", message: m.into() }
}

#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct ParameterAdd {
    /// The name expressions use: `${U_inf}`, or `U_inf` bare when it is one word (letters,
    /// digits, _). Not `/ $ { }`, and not a function or constant (pi, e, sin, …).
    pub name: String,
    /// Its value as typed, with a unit: "12 m/s", "60 km/h", "5 deg", "1.2 kg/m^3", or an
    /// expression of other parameters: "0.5 * ${rho} * ${U_inf}^2". A plain number is in SI
    /// units.
    pub value: String,
    /// What it is for, shown beside it.
    #[serde(default)]
    pub description: Option<String>,
}

#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct ParameterSet {
    /// The parameter to change (rename it with object.rename, kind "parameter").
    pub name: String,
    /// Its new value or expression; left out: unchanged.
    #[serde(default)]
    pub value: Option<String>,
    /// Its new description; left out: unchanged.
    #[serde(default)]
    pub description: Option<String>,
}

#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct ValueBind {
    /// Tree node of the number: "regions/Tunnel/Inlet", "physics/Fluid", "materials/Air",
    /// "stopping/Flow-throughs", "solvers/solver", "meshes/<mesh>", "derived_parts/<part>",
    /// "geometry/parts/<part>" for a wind tunnel's part, or "tunnel" for the wind tunnel's speed,
    /// rho and nu (in a wind-tunnel case the setup follows these).
    pub node: String,
    /// The number in the node, dotted for one of a list: "speed", "direction.0", "pressure",
    /// "initial.velocity.0", "gravity.2", "time_step", "density", "passes", "seconds"; a derived
    /// part's "shape.origin.2" or "shape.radius"; a part's "placement.translate.0",
    /// "placement.rotate.2" (an angle, e.g. "15 deg"; a plain number is in radians) or
    /// "placement.scale"; a mesh's "base_size" or "controls.<control>.surface_size".
    pub field: String,
    /// What it follows: "${U_inf}", "2 * U_inf", "${U_inf} * cos(${alpha})", "30 s".
    pub expression: String,
}

#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct ValueUnbind {
    pub node: String,
    pub field: String,
}

fn problem_json(e: &ParamError) -> Value {
    json!({"rule": e.problem.id(), "message": e.message, "hint": e.hint, "fixed": e.fixed, "start": e.start, "end": e.end})
}

/// A value as `parameter.list` shows it.
fn value_json(q: &Result<fluidcraft_case::Quantity, ParamError>) -> Value {
    match q {
        Ok(q) => json!({"value": q.si, "unit": params::unit_of(q.dim), "dimension": describe_dim(q.dim), "text": params::format(*q), "problem": null}),
        Err(e) => json!({"value": null, "problem": problem_json(e)}),
    }
}

/// The issues of the parameters and bindings, after a change.
fn problems(s: &Session) -> Vec<Value> {
    s.case.issues().into_iter().filter(|i| i.rule.starts_with("parameter.") || i.rule.starts_with("binding.")).map(|i| serde_json::to_value(i).unwrap_or_default()).collect()
}

/// Refuse a parameter whose own expression does not work: a typo, a unit, a name that does
/// not exist, a loop. Problems it causes elsewhere (a binding that no longer fits) are allowed
/// and come back as issues, so a change of units can go one parameter at a time.
fn check_own(case: &Case, name: &str, expression: &str) -> Result<(), ApiError> {
    let mut list = case.parameters.clone();
    match list.find(name) {
        Some(i) => list.0[i].expression = expression.to_string(),
        None => list.0.push(Parameter::new(name, expression)),
    }
    match Values::of(&list.0).get(name) {
        Some(Err(e)) if e.problem != Problem::Depends => Err(bad(format!("{name} = {expression}: {e}"))),
        _ => Ok(()),
    }
}

fn reply(s: &Session, name: &str) -> Result<Output, ApiError> {
    let p = s.case.parameters.by_name(name).ok_or_else(|| bad(format!("no parameter named \"{name}\"")))?;
    let values = s.case.parameter_values();
    let mut r = json!({"parameter": p, "node": node_path(Kind::Parameter, name).0, "used_by": s.case.parameter_users(name), "problems": problems(s)});
    if let Some(v) = values.get(name) {
        if let (Value::Object(m), Value::Object(x)) = (&mut r, value_json(v)) {
            m.extend(x);
        }
    }
    Ok(r.into())
}

pub(crate) fn parameter_add(s: &mut Session, p: ParameterAdd) -> Result<Output, ApiError> {
    let name = params::check_name(&p.name).map_err(bad)?;
    if s.case.parameters.find(&name).is_some() {
        return Err(bad(format!("there is a parameter \"{name}\" already: change it with parameter.set, or pick another name")));
    }
    check_own(&s.case, &name, &p.value)?;
    s.case.parameters.0.push(Parameter { name: name.clone(), expression: p.value.trim().to_string(), description: p.description.unwrap_or_default() });
    s.case.apply_bindings();
    reply(s, &name)
}

/// Change parameter `name`'s expression and/or description (`object.set` comes here too).
pub(crate) fn set_parameter(s: &mut Session, name: &str, value: Option<String>, description: Option<String>) -> Result<Output, ApiError> {
    let i = s.case.parameters.find(name).ok_or_else(|| {
        let near = params::closest(name, s.case.parameters.iter().map(|p| p.name.as_str())).map(|n| format!("; did you mean \"{n}\"?")).unwrap_or_default();
        bad(format!("no parameter named \"{name}\"{near}"))
    })?;
    if let Some(v) = &value {
        check_own(&s.case, name, v)?;
        s.case.parameters.0[i].expression = v.trim().to_string();
    }
    if let Some(d) = description {
        s.case.parameters.0[i].description = d;
    }
    s.case.apply_bindings();
    reply(s, name)
}

pub(crate) fn parameter_set(s: &mut Session, p: ParameterSet) -> Result<Output, ApiError> {
    set_parameter(s, &p.name, p.value, p.description)
}

pub(crate) fn parameter_list(s: &mut Session, _: crate::commands::NoParams) -> Result<Output, ApiError> {
    let c = &s.case;
    let values = c.parameter_values();
    let rows: Vec<Value> = c
        .parameters
        .iter()
        .map(|p| {
            let mut r = json!({"name": p.name, "expression": p.expression, "description": p.description, "used_by": c.parameter_users(&p.name)});
            if let (Value::Object(m), Some(Value::Object(x))) = (&mut r, values.get(&p.name).map(value_json)) {
                m.extend(x);
            }
            r
        })
        .collect();
    let bindings: Vec<Value> = c.bindings.iter().map(|b| binding_json(c, &values, b)).collect();
    Ok(json!({"parameters": rows, "bindings": bindings}).into())
}

fn binding_json(c: &Case, values: &Values, b: &Binding) -> Value {
    let dim = params::field_dim(&b.node, &b.field);
    let now = c.number_at(&b.node, &b.field).ok();
    let mut r = json!({"node": b.node, "field": b.field, "expression": b.expression, "value": now, "text": now.map(|x| show_in(x, dim))});
    if let Err(e) = c.check_binding(values, b) {
        r["problem"] = json!({"rule": e.rule, "message": e.message, "hint": e.hint, "fixed": e.fixed});
    }
    r
}

/// The number `node`/`field` names, as a binding keeps it. A wind-tunnel case's setup is made
/// from the tunnel's settings, so there the speed of its inlet is the tunnel's `speed` (node
/// `tunnel`). Its fluid is the material of its physics, whose density and viscosity bind as they
/// are; a case that bound the tunnel's `rho` or `nu` before keeps that binding: the material's
/// density is then the tunnel's `rho`, and its viscosity cannot follow on its own (Err says why).
/// Anything else as it is.
pub fn canonical(case: &Case, node: &str, field: &str) -> Result<(String, String), String> {
    let (node, field) = (node.trim().trim_matches('/'), field.trim());
    // a size of an automated mesh by its name ("surface_size", as value.set takes it): the
    // number of the mesh that keeps it
    if let (Some(mesh), Some(key)) = (crate::values::mesh_of(node), crate::values::mesh_field(field)) {
        return Ok((format!("meshes/{mesh}"), mesh_number(case, mesh, key)));
    }
    if !crate::setupedit::is_setup_case(&case.setup) {
        let seg: Vec<&str> = node.split('/').collect();
        let tunnel = |f: &str| Ok(("tunnel".to_string(), f.to_string()));
        let fluid = |m: &str| case.tunnel_material().is_some_and(|t| t.name == m);
        match (seg.as_slice(), field) {
            (["regions", r, b], "speed") if is_main_inlet(case, r, b) => return tunnel("speed"),
            (["materials", m], "density") if fluid(m) && case.binding("tunnel", "rho").is_some() => return tunnel("rho"),
            (["materials", m], "viscosity") if fluid(m) && case.binding("tunnel", "nu").is_some() => {
                return Err("the tunnel's kinematic viscosity (node \"tunnel\", field \"nu\") follows a parameter and sets this fluid's viscosity: unbind it first".into())
            }
            _ => {}
        }
    }
    Ok((node.to_string(), field.to_string()))
}

/// The field of automated mesh `mesh` that keeps its value `key` (one of
/// [`crate::values::MESH_FIELDS`]): `base_size`, `prism_layers`, `controls.growth`, …; a size is
/// `controls.surface_size.metres`, or `controls.surface_size.percent_of_base` while it is a
/// share of the base size.
fn mesh_number(case: &Case, mesh: &str, key: &str) -> String {
    use fluidcraft::case::{MeshKind, MeshLength, PolySource};
    match key {
        "base_size" | "prism_layers" => key.to_string(),
        "surface_size" | "wake_size" | "min_surface_size" | "total_thickness" => {
            let c = case.meshes.by_name(mesh).and_then(|m| match &m.kind {
                MeshKind::Polyhedral { source: PolySource::Automated { controls, .. } } => Some(controls),
                _ => None,
            });
            let now = c.and_then(|c| match key {
                "surface_size" => c.surface_size,
                "wake_size" => c.wake_size,
                "min_surface_size" => c.min_surface_size,
                _ => c.total_thickness,
            });
            let share = matches!(now, Some(MeshLength::PercentOfBase(_)));
            format!("controls.{key}.{}", if share { "percent_of_base" } else { "metres" })
        }
        // the wake refinement keeps its settings together
        "wake" => "controls.wake.off".into(),
        "wake_direction" => "controls.wake.direction".into(),
        "wake_length" => "controls.wake.length".into(),
        "wake_spread" => "controls.wake.spread_angle".into(),
        k => format!("controls.{k}"),
    }
}

/// The value of an automated mesh that `field` of node `node` keeps, when it is one: "base_size"
/// for `base_size`, "surface_size" for `controls.surface_size.metres`, "wake_length" for
/// `controls.wake.length`.
fn mesh_key(node: &str, field: &str) -> Option<&'static str> {
    crate::values::mesh_of(node)?;
    let f = field.strip_prefix("controls.").unwrap_or(field);
    match f {
        "wake.off" => return Some("wake"),
        "wake.direction" => return Some("wake_direction"),
        "wake.length" => return Some("wake_length"),
        "wake.spread_angle" => return Some("wake_spread"),
        _ => {}
    }
    crate::values::mesh_field(f.split('.').next().unwrap_or(f))
}

/// Is boundary `boundary` of region `region` the wind tunnel's inlet ([`Case::tunnel_inlet`]),
/// whose speed is the tunnel's?
fn is_main_inlet(case: &Case, region: &str, boundary: &str) -> bool {
    case.tunnel_inlet() == Some((region, boundary))
}

/// The binding of `node`/`field` (as [`canonical`] names the number), if it follows one.
pub fn binding_of<'a>(case: &'a Case, node: &str, field: &str) -> Option<&'a Binding> {
    let (n, f) = canonical(case, node, field).ok()?;
    case.binding(&n, &f)
}

/// The numbers of tree node `node` that follow an expression, by the field names the node
/// has (a wind-tunnel inlet's `speed` is kept as the tunnel's, see [`canonical`]).
pub fn bound_fields<'a>(case: &'a Case, node: &str) -> Vec<(String, &'a Binding)> {
    let node = node.trim().trim_matches('/');
    let mut v: Vec<(String, &Binding)> = case.bindings.iter().filter(|b| b.node == node).map(|b| (b.field.clone(), b)).collect();
    // the fields canonical keeps elsewhere
    for f in ["speed", "density"] {
        if let Ok((n, g)) = canonical(case, node, f) {
            if let Some(b) = case.binding(&n, &g).filter(|_| n != node) {
                v.push((f.to_string(), b));
            }
        }
    }
    v
}

pub(crate) fn value_bind(s: &mut Session, p: ValueBind) -> Result<Output, ApiError> {
    let (node, field) = canonical(&s.case, &p.node, &p.field).map_err(bad)?;
    // a size FluidCraft chooses for an automated mesh is first set to the value it has now
    if let (Err(_), Some(key)) = (s.case.number_at(&node, &field), mesh_key(&node, &field)) {
        if let Some(Ok(row)) = crate::values::mesh_get(&s.case, &node, key) {
            if let Some(Err(e)) = crate::values::mesh_change(&mut s.case, &node, key, Some(&row["value"])) {
                return Err(bad(format!("{key} of {node}: {e}")));
            }
        }
    }
    s.case.number_at(&node, &field).map_err(bad)?;
    let b = Binding { node: node.clone(), field: field.clone(), expression: p.expression.trim().to_string() };
    let values = s.case.parameter_values();
    let q = s.case.check_binding(&values, &b).map_err(|e| {
        let function = crate::given::as_function(s, &node, &field, &b.expression).unwrap_or_default();
        bad(format!("{field} of {node} = {}: {e}{function}", b.expression))
    })?;
    match s.case.bindings.iter().position(|x| x.is_at(&node, &field)) {
        Some(i) => s.case.bindings[i] = b.clone(),
        None => s.case.bindings.push(b.clone()),
    }
    // an expression replaces a table the number followed
    crate::given::expression_replaces_table(s, &node, &field);
    apply(s);
    let dim = params::field_dim(&node, &field);
    Ok(json!({"node": node, "field": field, "expression": b.expression, "value": q.si, "text": show_in(q.si, dim), "problems": problems(s)}).into())
}

pub(crate) fn value_unbind(s: &mut Session, p: ValueUnbind) -> Result<Output, ApiError> {
    let (node, field) = canonical(&s.case, &p.node, &p.field).unwrap_or_else(|_| (p.node.trim().trim_matches('/').to_string(), p.field.trim().to_string()));
    let Some(i) = s.case.bindings.iter().position(|b| b.is_at(&node, &field)) else {
        let here: Vec<&str> = s.case.bindings.iter().filter(|b| b.node == node).map(|b| b.field.as_str()).collect();
        let also = if here.is_empty() { String::new() } else { format!("; bound there: {}", here.join(", ")) };
        return Err(bad(format!("{field} of {node} does not follow an expression{also}")));
    };
    let b = s.case.bindings.remove(i);
    let now = s.case.number_at(&node, &b.field).ok();
    let dim = params::field_dim(&node, &b.field);
    Ok(json!({"node": node, "field": b.field, "was": b.expression, "value": now, "text": now.map(|x| show_in(x, dim))}).into())
}

/// Refuse to set or reset a number that follows an expression (`value.set`, `value.reset`).
pub(crate) fn not_bound(s: &Session, node: &str, field: &str) -> Result<(), ApiError> {
    match binding_of(&s.case, node, field) {
        Some(b) => Err(bad(format!("{field} of {node} follows {}: unbind it first (value.unbind)", b.expression))),
        None => Ok(()),
    }
}

/// Write every bound number ([`Case::apply_bindings`]); a wind tunnel's part a binding moved is
/// made again where it is now. Returns the numbers that changed.
fn apply(s: &mut Session) -> Vec<String> {
    let parts = s.case.bindings.iter().any(|b| b.node.starts_with("geometry/parts/")).then(|| s.case.tunnel.parts.clone());
    let changed = s.case.apply_bindings();
    if parts.is_some_and(|p| p != s.case.tunnel.parts) {
        s.case.sync_setup();
        // a part that cannot be made says so in the case's issues and the next parts command
        let _ = s.remake_part();
    }
    changed
}

/// After a command: numbers of objects the command deleted are unbound (not those of an inlet it
/// put aside, which comes back), and every bound number is written. `before` is the case before the
/// command, for a command that is journaled. Returns notes on numbers the command changed that
/// follow a parameter, and so were set back.
pub(crate) fn settle(s: &mut Session, before: Option<&Case>) -> Vec<String> {
    if s.case.bindings.is_empty() {
        return vec![];
    }
    if let Some(b) = before.filter(|b| b.bindings == s.case.bindings) {
        let gone = |n: &str| b.binding_node_exists(n) && !s.case.binding_node_exists(n) && !s.case.is_put_aside(n);
        let gone: Vec<String> = s.case.bindings.iter().filter(|x| gone(&x.node)).map(|x| x.node.clone()).collect();
        s.case.bindings.retain(|x| !gone.contains(&x.node));
    }
    let changed = apply(s);
    if changed.iter().any(|c| c.starts_with("stopping/")) {
        s.push_criteria();
    }
    match before {
        Some(b) if b.parameters == s.case.parameters && b.bindings == s.case.bindings => {
            changed.into_iter().map(|c| format!("{c} follows a parameter and keeps its value; unbind it (value.unbind) to set it by hand")).collect()
        }
        _ => vec![],
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The wind tunnel's inlet is the one on the −X side, also when another inlet comes first:
    /// only its speed is the tunnel's.
    #[test]
    fn the_tunnels_inlet_is_the_one_on_minus_x() {
        let mut case = Case::default();
        let r = &mut case.setup.regions.0[0];
        let mut side = r.boundaries.by_name("Inlet").unwrap().clone();
        (side.name, side.surfaces) = ("Side inlet".into(), vec!["domain/y-".into()]);
        r.boundaries.0.insert(0, side);
        assert!(is_main_inlet(&case, "Tunnel", "Inlet") && !is_main_inlet(&case, "Tunnel", "Side inlet"));
        assert_eq!(canonical(&case, "regions/Tunnel/Inlet", "speed"), Ok(("tunnel".into(), "speed".into())));
        assert_eq!(canonical(&case, "regions/Tunnel/Side inlet", "speed"), Ok(("regions/Tunnel/Side inlet".into(), "speed".into())));
        // the fluid is the material, bound as it is; a binding of the tunnel's density made
        // before is the material's density
        assert_eq!(canonical(&case, "materials/Air", "density"), Ok(("materials/Air".into(), "density".into())));
        assert_eq!(canonical(&case, "materials/Air", "viscosity"), Ok(("materials/Air".into(), "viscosity".into())));
        case.bindings.push(Binding { node: "tunnel".into(), field: "rho".into(), expression: "1.2".into() });
        case.bindings.push(Binding { node: "tunnel".into(), field: "nu".into(), expression: "1.5e-5".into() });
        assert_eq!(canonical(&case, "materials/Air", "density"), Ok(("tunnel".into(), "rho".into())));
        assert!(canonical(&case, "materials/Air", "viscosity").is_err());
    }
}
