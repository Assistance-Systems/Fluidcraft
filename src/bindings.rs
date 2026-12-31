// SPDX-License-Identifier: AGPL-3.0-or-later
//! Numbers of the case that follow parameters ("Bound values"; see [`fluidcraft_case::params`]).
//!
//! A binding names a number by its tree node and field: `regions/Tunnel/Inlet` `speed`,
//! `physics/Fluid` `initial.velocity.0`, `materials/Air` `density`, `stopping/<name>`
//! `passes`, `solvers/solver` …, and `tunnel` `speed`, `nu` or `rho` for the wind tunnel's
//! settings, which the setup of a wind-tunnel case follows, and `geometry/parts/<name>`
//! `placement.translate.0`, `placement.rotate.2` (radians, as every angle bound) or
//! `placement.scale` for a wind tunnel's part. After every change the command layer calls
//! [`Case::apply_bindings`], which writes each binding's value into its number (a
//! `Resolved` one becomes your value, locked); the case's issues say which binding cannot, and
//! why. The case is read and written as JSON here, so any number of it can be bound without
//! new code.

use crate::case::{node_path, Case, CaseIssue, Kind, NodePath};
use fluidcraft_case::params::{self, Binding, Problem, Values};
use fluidcraft_case::units::{Dim, Quantity};
use serde_json::{json, Value};
use std::collections::HashMap;

/// The tunnel settings a binding can follow.
pub const TUNNEL_FIELDS: [&str; 3] = ["speed", "nu", "rho"];

/// Where a binding's node lives in the case.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
enum Root {
    Setup,
    Tunnel,
    Solver,
    Meshes,
    Stopping,
    Reports,
    Monitors,
    Scenes,
    DerivedParts,
    /// A wind tunnel's parts (`[[tunnel.parts]]`), at `geometry/parts/<name>`.
    Parts,
}

fn root_of(node: &str) -> Option<(Root, &str)> {
    let node = node.trim_matches('/');
    if let Some(name) = node.strip_prefix("geometry/parts/") {
        return Some((Root::Parts, name));
    }
    let (folder, rest) = node.split_once('/').unwrap_or((node, ""));
    let r = match folder {
        "tunnel" => Root::Tunnel,
        "solvers" | "solver" => Root::Solver,
        "meshes" => Root::Meshes,
        "stopping" => Root::Stopping,
        "reports" => Root::Reports,
        "plots" => Root::Monitors,
        "scenes" => Root::Scenes,
        "derived_parts" => Root::DerivedParts,
        f if params::setup_folder(f).is_some() => Root::Setup,
        _ => return None,
    };
    Some((r, rest))
}

/// Why a binding cannot set its number.
#[derive(Clone, Debug, PartialEq)]
pub struct BindingError {
    /// The issue's rule: `binding.invalid`, `binding.unknown`, `binding.depends`,
    /// `binding.dimension` or `binding.target_missing`.
    pub rule: &'static str,
    pub message: String,
    pub hint: String,
    /// The expression put right, when it misspells a parameter's name.
    pub fixed: Option<String>,
}

impl std::fmt::Display for BindingError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "{}", self.message)?;
        if !self.hint.is_empty() {
            write!(f, "; {}", self.hint)?;
        }
        Ok(())
    }
}

fn missing(message: String) -> BindingError {
    BindingError { rule: "binding.target_missing", message, hint: "unbind it (value.unbind), or bind a number the node has".into(), fixed: None }
}

fn segments(r: &str) -> Vec<&str> {
    r.split('/').filter(|s| !s.is_empty()).collect()
}

/// The JSON object of `node` in its root's JSON (`rest` is the node's path after the folder).
fn node_in<'a>(root: Root, j: &'a mut Value, rest: &str, node: &str) -> Result<&'a mut Value, String> {
    match root {
        Root::Setup => params::setup_node_mut(j, node),
        Root::Tunnel if rest.is_empty() => Ok(j),
        Root::Tunnel => Err(format!("the wind tunnel's numbers are fields of the node \"tunnel\": {}", TUNNEL_FIELDS.join(", "))),
        Root::Solver => params::descend(j, &segments(rest.strip_prefix("solver").unwrap_or(rest)), node),
        _ => {
            let folder = node.trim_matches('/').split('/').next().unwrap_or("");
            let mut seg = segments(rest).into_iter();
            let name = seg.next().ok_or_else(|| format!("give the object's name after {folder}/"))?;
            let o = params::named(j, name).ok_or_else(|| format!("there is no \"{name}\" in {folder}"))?;
            params::descend(o, &seg.collect::<Vec<_>>(), node)
        }
    }
}

/// The field a binding names, in `roots` (the case's JSON, one root at a time, made when first
/// needed).
fn target<'a>(case: &Case, roots: &'a mut HashMap<Root, Value>, node: &str, field: &str) -> Result<(Root, &'a mut Value), String> {
    let (root, rest) = root_of(node).ok_or_else(|| {
        format!("\"{node}\" is not a node with numbers: give one such as regions/Tunnel/Inlet, physics/Fluid, materials/Air, stopping/<name>, solvers/solver or tunnel")
    })?;
    if root == Root::Tunnel && !TUNNEL_FIELDS.contains(&field) {
        return Err(format!("the wind tunnel's numbers that can follow parameters are {}", TUNNEL_FIELDS.join(", ")));
    }
    let j = roots.entry(root).or_insert_with(|| case.root_json(root));
    let o = node_in(root, j, rest, node)?;
    Ok((root, params::field_mut(o, field, node)?))
}

impl Case {
    /// The wind tunnel's inlet, whose speed is the tunnel's: of the setup's first region, the
    /// velocity inlet on the −X side, else the first on a side of the domain, else the first
    /// one. Its region's name and its own.
    pub fn tunnel_inlet(&self) -> Option<(&str, &str)> {
        let r = self.setup.regions.get(0)?;
        crate::model::main_inlet(r).map(|b| (r.name.as_str(), b.name.as_str()))
    }

    fn root_json(&self, r: Root) -> Value {
        let v = match r {
            Root::Setup => serde_json::to_value(&self.setup),
            Root::Tunnel => serde_json::to_value(&self.tunnel),
            Root::Solver => serde_json::to_value(&self.solver),
            Root::Meshes => serde_json::to_value(&self.meshes),
            Root::Stopping => serde_json::to_value(&self.stopping),
            Root::Reports => serde_json::to_value(&self.reports),
            Root::Monitors => serde_json::to_value(&self.monitors),
            Root::Scenes => serde_json::to_value(&self.scenes),
            Root::DerivedParts => serde_json::to_value(&self.derived_parts),
            Root::Parts => return self.parts_json(),
        };
        v.unwrap_or(Value::Null)
    }

    /// The wind tunnel's parts as JSON, each with its placement (also where it is none), its
    /// turns in radians as every angle a binding writes.
    fn parts_json(&self) -> Value {
        let mut v = serde_json::to_value(&self.tunnel.parts).unwrap_or(Value::Null);
        for (p, j) in self.tunnel.parts.iter().zip(v.as_array_mut().into_iter().flatten()) {
            let mut pl = serde_json::to_value(&p.placement).unwrap_or(Value::Null);
            pl["rotate"] = json!(p.placement.rotate.map(f64::to_radians));
            j["placement"] = pl;
        }
        v
    }

    fn set_root_json(&mut self, r: Root, v: Value) -> Result<(), serde_json::Error> {
        match r {
            Root::Setup => {
                let mut s: fluidcraft_case::setup::Setup = serde_json::from_value(v)?;
                s.meshes_as_in(&self.setup);
                s.refresh_auto();
                self.setup = s;
            }
            Root::Tunnel => self.tunnel = serde_json::from_value(v)?,
            Root::Solver => self.solver = serde_json::from_value(v)?,
            Root::Meshes => self.meshes = serde_json::from_value(v)?,
            Root::Stopping => self.stopping = serde_json::from_value(v)?,
            Root::Reports => self.reports = serde_json::from_value(v)?,
            Root::Monitors => self.monitors = serde_json::from_value(v)?,
            Root::Scenes => self.scenes = serde_json::from_value(v)?,
            Root::DerivedParts => self.derived_parts = serde_json::from_value(v)?,
            Root::Parts => {
                // back to degrees; a turn the binding left keeps its number exactly
                let mut v = v;
                for j in v.as_array_mut().into_iter().flatten() {
                    let was = self.tunnel.parts.iter().find(|p| j["name"] == p.name.as_str()).map(|p| p.placement.rotate);
                    for (k, x) in j.pointer_mut("/placement/rotate").and_then(Value::as_array_mut).into_iter().flatten().enumerate() {
                        let Some(rad) = x.as_f64() else { continue };
                        *x = json!(match was {
                            Some(w) if w[k].to_radians() == rad => w[k],
                            _ => rad.to_degrees(),
                        });
                    }
                }
                self.tunnel.parts = serde_json::from_value(v)?;
            }
        }
        Ok(())
    }

    /// The parameters' values, evaluated in dependency order.
    pub fn parameter_values(&self) -> Values {
        Values::of(&self.parameters.0)
    }

    /// The number at `node`/`field` now (a `Resolved` one's value), or why there is none.
    pub fn number_at(&self, node: &str, field: &str) -> Result<f64, String> {
        let mut roots = HashMap::new();
        let (_, f) = target(self, &mut roots, node, field)?;
        params::number_of(f).ok_or_else(|| format!("{field} of {node} is not a number"))
    }

    /// The dimension of the number at `node`/`field`, when it is known: by its name ([`params::field_dim`]), else by its
    /// type ([`Case::number_by_type`]).
    pub fn number_dim(&self, node: &str, field: &str) -> Option<Dim> {
        params::field_dim(node, field).or_else(|| self.number_by_type(node, field).map(|(d, _)| d))
    }

    /// What the number at `node`/`field` is, where a type beside it says so ([`params::by_type`]): its dimension, and what
    /// it is called.
    pub fn number_by_type(&self, node: &str, field: &str) -> Option<(Dim, &'static str)> {
        let (root, rest) = root_of(node)?;
        // (such a number stands in an object of its own)
        let mut j = field.contains('.').then(|| self.root_json(root))?;
        params::by_type(node_in(root, &mut j, rest, node).ok()?, field)
    }

    /// The binding of `node`/`field`, if it follows an expression.
    pub fn binding(&self, node: &str, field: &str) -> Option<&Binding> {
        self.bindings.iter().find(|b| b.is_at(node, field))
    }

    /// The value binding `b` gives its number, or why it cannot set it.
    pub fn check_binding(&self, values: &Values, b: &Binding) -> Result<Quantity, BindingError> {
        self.check_in(values, b, &mut HashMap::new())
    }

    fn check_in(&self, values: &Values, b: &Binding, roots: &mut HashMap<Root, Value>) -> Result<Quantity, BindingError> {
        let (_, f) = target(self, roots, &b.node, &b.field).map_err(missing)?;
        if params::number_of(f).is_none() {
            let mut probe = f.clone();
            let why = params::write_number(&mut probe, 0.0).err().unwrap_or_else(|| "is not a number".into());
            return Err(missing(format!("{} of {} {why}", b.field, b.node)));
        }
        let mut probe = f.clone();
        let q = values.eval(&b.expression).map_err(|e| BindingError {
            rule: match e.problem {
                Problem::Invalid => "binding.invalid",
                Problem::Unknown => "binding.unknown",
                Problem::Cycle | Problem::Depends => "binding.depends",
            },
            message: e.message,
            hint: e.hint,
            fixed: e.fixed,
        })?;
        let want = self.number_dim(&b.node, &b.field);
        params::fits(q, want).map_err(|m| BindingError {
            rule: "binding.dimension",
            message: m,
            hint: match want {
                Some(d) => format!("make the expression come out in {}", params::unit_of(d)),
                None => String::new(),
            },
            fixed: None,
        })?;
        params::write_number(&mut probe, q.si).map_err(|m| BindingError { rule: "binding.invalid", message: format!("{} {m}", b.field), hint: String::new(), fixed: None })?;
        Ok(q)
    }

    /// Write every binding's value into the number it names, the tunnel's first (the setup a
    /// wind-tunnel case makes from them follows). A binding with a problem leaves its number as
    /// it is ([`Case::issues`] names the problem). Returns the numbers that changed, as
    /// `node field`.
    pub fn apply_bindings(&mut self) -> Vec<String> {
        self.apply_bindings_with(true)
    }

    /// [`Case::apply_bindings`]; `sync`: bring the setup in step with changed tunnel settings.
    pub(crate) fn apply_bindings_with(&mut self, sync: bool) -> Vec<String> {
        if self.bindings.is_empty() {
            return vec![];
        }
        let values = self.parameter_values();
        let mut changed = vec![];
        for tunnel in [true, false] {
            let mut roots = HashMap::new();
            let mut dirty = vec![];
            for b in &self.bindings {
                if !root_of(&b.node).is_some_and(|(r, _)| (r == Root::Tunnel) == tunnel) {
                    continue;
                }
                let Ok(q) = self.check_in(&values, b, &mut roots) else { continue };
                let Ok((root, f)) = target(self, &mut roots, &b.node, &b.field) else { continue };
                if params::write_number(f, q.si) == Ok(true) {
                    if !dirty.contains(&root) {
                        dirty.push(root);
                    }
                    changed.push(format!("{} {}", b.node, b.field));
                }
                // one of a solid's properties makes them all yours, as where one is typed: its material sets them else
                if let Some((all, _)) = b.field.split_once(".value.") {
                    if let Ok((_, all)) = target(self, &mut roots, &b.node, all) {
                        params::keep(all);
                    }
                }
                // a side of a region's domain with a length of its own makes all six yours, as where
                // one is set: an automatic domain goes by its rule, whatever lengths it has
                if b.field.starts_with("domain.") {
                    let Ok((root, automatic)) = target(self, &mut roots, &b.node, "domain.automatic") else { continue };
                    if *automatic == json!(true) {
                        *automatic = json!(false);
                        if !dirty.contains(&root) {
                            dirty.push(root);
                        }
                    }
                }
            }
            for r in dirty {
                if let Some(j) = roots.remove(&r) {
                    // a number that does not fit keeps the old one; the issue names the binding
                    let _ = self.set_root_json(r, j);
                }
            }
            if tunnel && sync && !changed.is_empty() {
                // the tunnel's speed is its main inlet's too, also when you changed that inlet
                if changed.iter().any(|c| c == "tunnel speed") {
                    self.set_free_stream_speed(self.tunnel.speed);
                }
                self.sync_setup();
            }
        }
        changed
    }

    /// The other parameters that use parameter `name`.
    pub fn parameters_using(&self, name: &str) -> Vec<&str> {
        self.parameters.iter().filter(|p| p.name != name && params::references(&p.expression).iter().any(|r| r == name)).map(|p| p.name.as_str()).collect()
    }

    /// The bindings whose expression uses parameter `name`.
    pub fn bindings_using(&self, name: &str) -> Vec<&Binding> {
        self.bindings.iter().filter(|b| params::references(&b.expression).iter().any(|r| r == name)).collect()
    }

    /// The expression reports that use parameter `name` (and no report of that name).
    pub fn reports_using(&self, name: &str) -> Vec<&str> {
        if self.reports.find(name).is_some() {
            return vec![];
        }
        self.reports
            .iter()
            .filter(|r| matches!(&r.kind, crate::case::ReportKind::Expression { expression, .. } if params::references(expression).iter().any(|x| x == name)))
            .map(|r| r.name.as_str())
            .collect()
    }

    /// The boundary values whose function uses parameter `name`: the boundary's tree node and the field.
    pub fn functions_using(&self, name: &str) -> Vec<(NodePath, &str)> {
        let mut v = vec![];
        for r in self.setup.regions.iter() {
            for b in r.boundaries.iter() {
                let used = b.functions.iter().filter(|f| f.references().iter().any(|x| x == name));
                v.extend(used.map(|f| (NodePath::new(&["regions", &r.name, &b.name]), f.field.as_str())));
            }
        }
        v
    }

    /// What uses parameter `name`, in words: `parameter "Re"`, `regions/Tunnel/Inlet speed`,
    /// `report "Drag per speed"`.
    pub fn parameter_users(&self, name: &str) -> Vec<String> {
        let mut v: Vec<String> = self.parameters_using(name).into_iter().map(|p| format!("parameter \"{p}\"")).collect();
        v.extend(self.bindings_using(name).into_iter().map(|b| format!("{} {}", b.node, b.field)));
        v.extend(self.functions_using(name).into_iter().map(|(node, field)| format!("{} {field} (function)", node.0)));
        v.extend(self.reports_using(name).into_iter().map(|r| format!("report \"{r}\"")));
        v
    }

    /// Bindings on node `old` and the nodes under it move to `new` (the object was renamed).
    pub fn follow_binding_nodes(&mut self, old: &str, new: &str) {
        for b in &mut self.bindings {
            if b.node == old {
                b.node = new.to_string();
            } else if let Some(rest) = b.node.strip_prefix(old).filter(|r| r.starts_with('/')) {
                b.node = format!("{new}{rest}");
            }
        }
    }

    /// Bindings on node `old` and the nodes under it go to each of `pieces` instead (the object
    /// was split into them, each with its settings).
    pub fn split_binding_nodes(&mut self, old: &str, pieces: &[String]) {
        let mut moved = vec![];
        for b in &self.bindings {
            let rest = if b.node == old { Some("") } else { b.node.strip_prefix(old).filter(|r| r.starts_with('/')) };
            if let Some(rest) = rest {
                moved.extend(pieces.iter().map(|p| Binding { node: format!("{p}{rest}"), ..b.clone() }));
            }
        }
        if !moved.is_empty() {
            self.drop_bindings_under(old);
            self.bindings.extend(moved);
        }
    }

    /// Unbind the numbers of node `node` and the nodes under it (the object is gone).
    pub fn drop_bindings_under(&mut self, node: &str) {
        self.bindings.retain(|b| !(b.node == node || b.node.strip_prefix(node).is_some_and(|r| r.starts_with('/'))));
    }

    /// The numbers of tree node `node` a binding can follow, as dotted field paths (`speed`,
    /// `direction.0`, `thermal.value`); none when there is no such node.
    pub fn node_numbers(&self, node: &str) -> Vec<String> {
        self.node_quantities(node).into_iter().map(|(f, _)| f).collect()
    }

    /// [`Case::node_numbers`], each with its dimension where that is known ([`Case::number_dim`]).
    pub fn node_quantities(&self, node: &str) -> Vec<(String, Option<Dim>)> {
        let Some((root, rest)) = root_of(node) else { return vec![] };
        if root == Root::Tunnel {
            return TUNNEL_FIELDS.iter().map(|f| (f.to_string(), params::field_dim(node, f))).collect();
        }
        let mut j = self.root_json(root);
        let Ok(o) = node_in(root, &mut j, rest, node) else { return vec![] };
        let with_its_kind = |f: String| {
            let dim = params::field_dim(node, &f).or_else(|| params::by_type(o, &f).map(|(d, _)| d));
            (f, dim)
        };
        params::number_fields(o).into_iter().map(with_its_kind).collect()
    }

    /// Whether the object at a binding's node exists (its field may not).
    pub fn binding_node_exists(&self, node: &str) -> bool {
        let Some((root, rest)) = root_of(node) else { return false };
        let mut j = self.root_json(root);
        node_in(root, &mut j, rest, node).is_ok()
    }

    /// Whether `node` is, or is in, an inlet that waits for the solver to run on its mesh again
    /// ([`Case::inlets_follow_the_mesh`]).
    pub fn is_put_aside(&self, node: &str) -> bool {
        let (node, region) = (NodePath::from(node.trim_matches('/')), self.setup.regions.get(0).map_or("", |r| r.name.as_str()));
        self.setup.other_inlets.iter().any(|b| node.starts_with(&NodePath::new(&["regions", region, &b.name])))
    }

    /// Problems of the parameters and the bindings, each at its tree node.
    pub(crate) fn parameter_issues(&self) -> Vec<CaseIssue> {
        if self.parameters.is_empty() && self.bindings.is_empty() {
            return vec![];
        }
        let values = self.parameter_values();
        let mut v = vec![];
        for p in self.parameters.iter() {
            let Some(Err(e)) = values.get(&p.name) else { continue };
            let rule = match e.problem {
                Problem::Invalid => "parameter.invalid",
                Problem::Unknown => "parameter.unknown",
                Problem::Cycle => "parameter.cycle",
                Problem::Depends => "parameter.depends",
            };
            let mut i = CaseIssue::warning(node_path(Kind::Parameter, &p.name), format!("parameter \"{}\" = {}: {}", p.name, p.expression, e.message)).rule(rule);
            if !e.hint.is_empty() {
                i = i.hint(e.hint.clone());
            }
            if let Some(f) = &e.fixed {
                i = i.fix(format!("Use {f}"), "parameter.set", json!({ "name": p.name, "value": f }));
            }
            v.push(i);
        }
        let mut roots = HashMap::new();
        for b in &self.bindings {
            let Err(e) = self.check_in(&values, b, &mut roots) else { continue };
            let node = binding_tree_node(self, b);
            // an inlet put aside with its mesh comes back with its numbers
            if e.rule == "binding.target_missing" && self.is_put_aside(&b.node) {
                continue;
            }
            let i = if e.rule == "binding.target_missing" {
                CaseIssue::warning(node, format!("{} follows {}, but {}", b.field, b.expression, e.message))
            } else {
                let keeps = self.number_at(&b.node, &b.field).map(|x| format!("; it keeps {}", show_in(x, self.number_dim(&b.node, &b.field)))).unwrap_or_default();
                CaseIssue::error(node, format!("{} follows {}: {}{keeps}", b.field, b.expression, e.message))
            };
            let mut i = i.rule(e.rule);
            if !e.hint.is_empty() {
                i = i.hint(e.hint.clone());
            }
            i = match &e.fixed {
                Some(f) => i.fix(format!("Use {f}"), "value.bind", json!({ "node": b.node, "field": b.field, "expression": f })),
                None => i.fix("Unbind it (keep the number)", "value.unbind", json!({ "node": b.node, "field": b.field })),
            };
            v.push(i);
        }
        v
    }
}

/// The tree node a binding's problems show at: its node; the wind tunnel's speed at its inlet
/// ([`Case::tunnel_inlet`]) and its fluid at its material ([`Case::tunnel_material`]), where the
/// tree shows them.
pub fn binding_tree_node(case: &Case, b: &Binding) -> NodePath {
    match (b.node.trim_matches('/'), b.field.as_str()) {
        ("tunnel", "speed") => NodePath::from(case.tunnel_inlet().map_or("regions/Tunnel/Inlet".to_string(), |(r, i)| format!("regions/{r}/{i}")).as_str()),
        ("tunnel", _) => case.tunnel_material().map_or_else(|| NodePath::from("physics/Fluid"), |m| NodePath::new(&["materials", &m.name])),
        (n, _) => NodePath::from(n),
    }
}

/// A number in SI with the unit of its dimension: "12 m/s".
pub fn show_in(si: f64, dim: Option<Dim>) -> String {
    let u = dim.map(params::unit_of).unwrap_or_default();
    if u.is_empty() {
        params::show(si)
    } else {
        format!("{} {u}", params::show(si))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::case::Edit;
    use fluidcraft_case::params::Parameter;

    fn bind(c: &mut Case, node: &str, field: &str, e: &str) {
        c.bindings.push(Binding { node: node.into(), field: field.into(), expression: e.into() });
    }

    #[test]
    fn bindings_write_the_case_and_follow_renames() {
        let mut c = Case::default();
        c.parameters.add(Parameter::new("U_inf", "25 m/s"));
        c.parameters.add(Parameter::new("T_end", "0.5 s"));
        bind(&mut c, "tunnel", "speed", "${U_inf}");
        bind(&mut c, "stopping/Flow-throughs", "passes", "2 * 3");
        bind(&mut c, "physics/Fluid", "time_step", "${T_end} / 1000");
        let name = c.setup.physics.get(0).unwrap().name.clone();
        c.bindings[2].node = format!("physics/{name}");
        let changed = c.apply_bindings();
        assert_eq!(changed.len(), 3, "{changed:?}");
        assert_eq!(c.tunnel.speed, 25.0);
        assert_eq!(c.setup.inflow_speed(c.setup.regions.get(0).unwrap()), Some(25.0), "the setup follows the tunnel");
        assert!(matches!(c.stopping.get(0).unwrap().kind, crate::case::StopKind::FlowThroughs { passes } if passes == 6.0));
        let ts = &c.setup.physics.get(0).unwrap().time_step;
        assert!((ts.value - 5e-4).abs() < 1e-12 && ts.locked, "a bound automatic value is yours and locked");
        assert!(c.apply_bindings().is_empty(), "nothing changes the second time");
        assert_eq!(c.node_numbers("tunnel"), ["speed", "nu", "rho"]);
        assert!(c.node_numbers("regions/Tunnel/Inlet").contains(&"direction.2".to_string()), "{:?}", c.node_numbers("regions/Tunnel/Inlet"));
        assert!(c.node_numbers("stopping/Flow-throughs").contains(&"passes".to_string()));
        assert!(c.node_numbers("regions/Tunnel/Nowhere").is_empty());
        assert!(c.issues().iter().all(|i| !i.rule.starts_with("binding.") && !i.rule.starts_with("parameter.")));

        // a parameter's new name follows into expressions; a criterion's into the binding
        c.apply(Edit::Rename { kind: Kind::Parameter, name: "U_inf".into(), new_name: "U".into() }).unwrap();
        assert_eq!(c.bindings[0].expression, "${U}");
        c.apply(Edit::Rename { kind: Kind::Stop, name: "Flow-throughs".into(), new_name: "Passes".into() }).unwrap();
        assert_eq!(c.bindings[1].node, "stopping/Passes");
        // a parameter in use cannot go; one that is not can
        let e = c.apply(Edit::Delete { kind: Kind::Parameter, name: "U".into() }).unwrap_err();
        assert!(e.contains("tunnel speed") && e.contains("value.unbind"), "{e}");
        // a criterion that goes takes its binding along
        c.apply(Edit::Delete { kind: Kind::Stop, name: "Passes".into() }).unwrap();
        assert_eq!(c.bindings.len(), 2);

        // the case file keeps both, and an unchanged case writes the same file
        let text = c.to_toml().unwrap();
        assert!(text.contains("[[parameters]]") && text.contains("[[bindings]]"), "{text}");
        let back = Case::from_toml(&text).unwrap();
        assert_eq!((back.parameters.clone(), back.bindings.clone()), (c.parameters.clone(), c.bindings.clone()));
        assert_eq!(back.to_toml().unwrap(), text);
        assert!(!Case::default().to_toml().unwrap().contains("parameters"), "no parameters, no section");

        // a file edited by hand: the numbers follow at once
        let edited = text.replace("expression = \"25 m/s\"", "expression = \"30 m/s\"");
        assert_eq!(Case::from_toml(&edited).unwrap().tunnel.speed, 30.0);
    }

    /// The heat a solid makes and what it is made of follow parameters as other numbers do, each in a unit of its own kind.
    #[test]
    fn a_solids_heat_and_material_follow_parameters() {
        use fluidcraft_case::solid::{HeatSource, Solid};
        let mut c = Case::default();
        c.setup.solids.add(Solid { heat_source: Some(HeatSource::Total { value: 5.0 }), ..Solid::part("Chip", "Body", "Copper") });
        let numbers = c.node_numbers("solids/Chip");
        assert!(["heat_source.value", "properties.value.conductivity"].iter().all(|f| numbers.contains(&f.to_string())), "{numbers:?}");
        c.parameters.add(Parameter::new("Q", "0.02 kW"));
        c.parameters.add(Parameter::new("k", "200 W/(m*K)"));
        bind(&mut c, "solids/Chip", "heat_source.value", "${Q}");
        bind(&mut c, "solids/Chip", "properties.value.conductivity", "${k}");
        assert_eq!(c.apply_bindings().len(), 2);
        let chip = |c: &Case| c.setup.solids.by_name("Chip").unwrap().clone();
        assert_eq!(chip(&c).heat_source, Some(HeatSource::Total { value: 20.0 }));
        // one of its material's numbers makes them all yours: the material would set them again
        let copper = Solid::part("Chip", "Body", "Copper").properties.value;
        let now = chip(&c).properties;
        assert_eq!((now.locked, now.value.conductivity, now.value.density), (true, 200.0, copper.density));
        assert!(c.apply_bindings().is_empty(), "nothing changes the second time");

        // watts are not what is made in each cubic metre
        let q = Binding { node: "solids/Chip".into(), field: "heat_source.value".into(), expression: "${Q}".into() };
        assert!(c.check_binding(&c.parameter_values(), &q).is_ok());
        c.setup.solids.get_mut(0).unwrap().heat_source = Some(HeatSource::PerVolume { value: 1e6 });
        let e = c.check_binding(&c.parameter_values(), &q).unwrap_err();
        assert_eq!(e.rule, "binding.dimension");
        assert!(e.message.contains("it is a power (W), and the field needs a power per volume (W/m³)"), "{e}");
        let told = c.issues().into_iter().find(|i| i.rule == "binding.dimension").unwrap().message;
        assert!(told.ends_with("; it keeps 1.000e6 W/m³"), "{told}");
    }

    /// One side of the domain that follows a parameter makes all six lengths yours: an automatic
    /// domain is sized by the solver's rule, whatever lengths it has.
    #[test]
    fn a_bound_side_of_the_domain_counts() {
        let mut c = Case::default();
        let domain = |c: &Case| c.setup.regions.get(0).unwrap().domain.clone();
        let rule = domain(&c);
        assert!(rule.automatic);
        c.parameters.add(Parameter::new("Behind", "6"));
        bind(&mut c, "regions/Tunnel", "domain.x_max", "${Behind}");
        // also where it is the length it had: the rule may be another one for another solver
        c.apply_bindings();
        assert!(!domain(&c).automatic && domain(&c).sides() == rule.sides(), "{:?}", domain(&c));
        c.parameters = Default::default();
        c.parameters.add(Parameter::new("Behind", "9"));
        c.apply_bindings();
        assert_eq!((domain(&c).x_max, domain(&c).x_min), (9.0, rule.x_min));
        // the other sides handed back to the rule leave the bound one as it is
        c.setup.regions.0[0].domain = rule;
        c.apply_bindings();
        assert_eq!((domain(&c).x_max, domain(&c).automatic), (9.0, false));
    }

    #[test]
    fn problems_are_issues_with_fixes() {
        let mut c = Case::default();
        c.parameters.add(Parameter::new("U_inf", "25 m/s"));
        c.parameters.add(Parameter::new("L", "${M} * 2"));
        c.parameters.add(Parameter::new("M", "${L}"));
        bind(&mut c, "tunnel", "speed", "${U_in}");
        bind(&mut c, "tunnel", "rho", "${U_inf}");
        bind(&mut c, "stopping/Gone", "passes", "3");
        let speed = c.tunnel.speed;
        c.apply_bindings();
        assert_eq!(c.tunnel.speed, speed, "a binding with a problem leaves its number");
        let issues = c.issues();
        let find = |rule: &str| issues.iter().find(|i| i.rule == rule).unwrap_or_else(|| panic!("{rule} in {issues:#?}"));
        let unknown = find("binding.unknown");
        assert_eq!(unknown.node.0, "regions/Tunnel/Inlet");
        let fix = unknown.fix.as_ref().unwrap();
        assert_eq!((fix.command.as_str(), &fix.params["expression"]), ("value.bind", &json!("${U_inf}")));
        let dim = find("binding.dimension");
        assert!(dim.message.contains("a speed (m/s)") && dim.message.contains("a density"), "{}", dim.message);
        assert!(dim.is_error());
        let gone = find("binding.target_missing");
        assert_eq!(gone.fix.as_ref().unwrap().command, "value.unbind");
        assert!(find("parameter.cycle").message.contains("L uses M, which uses L"));
        // the tunnel's speed shows at its inlet, the one on the −X side, whatever its name
        let r = &mut c.setup.regions.0[0];
        let i = r.boundaries.find("Inlet").unwrap();
        r.boundaries.0[i].name = "Inflow".into();
        let mut side = r.boundaries.0[i].clone();
        (side.name, side.surfaces) = ("Side inlet".into(), vec!["domain/y-".into()]);
        r.boundaries.0.insert(0, side);
        assert_eq!(c.tunnel_inlet(), Some(("Tunnel", "Inflow")));
        assert_eq!(binding_tree_node(&c, &c.bindings[0]).0, "regions/Tunnel/Inflow");
    }
}
