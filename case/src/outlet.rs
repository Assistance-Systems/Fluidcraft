// SPDX-License-Identifier: AGPL-3.0-or-later
//! What an outlet does when flow tries to come back in, how much it lets out, and how outflows
//! share the flow.
//!
//! - Backflow at a pressure outlet ([`Backflow`]): `normal` is the plain pressure outlet, which
//!   lets in flow that comes back. With one fluid it was at rest outside, at the outlet's
//!   pressure: it comes straight in, at the speed that pressure drives, and the face has the
//!   pressure p − ½ρu² (Fluent's default: the gauge pressure is the total pressure of the
//!   backflow, which is normal to the boundary). With a free surface or two fluids it has the
//!   velocity of the cell next to the face. `prevent` closes the faces where the flow would come
//!   in, each iteration (Fluent's "Prevent Reverse Flow").
//! - A target mass flow ([`Boundary::target_mass_flow`]): the outlet's pressure follows the
//!   flow, so that the mass flow through it approaches the target (Fluent's "Target Mass Flow
//!   Rate", STAR-CCM+'s outlet flow specification).
//! - A flow-split outlet ([`BoundaryKind::Outflow`]): zero-gradient outflow that takes its
//!   `split` share of the mass that has to leave (STAR-CCM+ "Flow-Split Outlet", Fluent "Outflow"
//!   with Flow Rate Weighting). Splits add up to 1; it is not combined with pressure outlets. Fluid
//!   may come back in through a part of it: it was at rest outside.

use crate::issue::{Issue, NodePath};
use crate::setup::{Boundary, BoundaryKind, Continuum, Region, ThermalBc};
use serde::{Deserialize, Serialize};
use serde_json::json;

/// What a pressure outlet does with flow that would come back in.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum Backflow {
    /// Let it in, from still surroundings at the outlet's pressure (the plain pressure outlet).
    #[default]
    Normal,
    /// Do not let it in: faces where the flow would come in are closed, like a wall, for that
    /// iteration.
    Prevent,
}

impl Backflow {
    pub const ALL: [Backflow; 2] = [Backflow::Normal, Backflow::Prevent];

    /// The id as commands and the case file write it.
    pub fn id(self) -> &'static str {
        match self {
            Backflow::Normal => "normal",
            Backflow::Prevent => "prevent",
        }
    }

    /// What Studio's drop-down says.
    pub fn label(self) -> &'static str {
        match self {
            Backflow::Normal => "Normal (let it in)",
            Backflow::Prevent => "Prevent (close those faces)",
        }
    }

    pub fn is_default(&self) -> bool {
        *self == Backflow::Normal
    }
}

/// The checks of the outlet settings of region `r`.
pub fn region_issues(r: &Region, node: &NodePath) -> Vec<Issue> {
    let mut v = Vec::new();
    let outflows: Vec<&Boundary> = r.boundaries.iter().filter(|b| matches!(b.kind, BoundaryKind::Outflow { .. })).collect();
    let splits: Vec<f64> = outflows
        .iter()
        .map(|b| match b.kind {
            BoundaryKind::Outflow { split } => split,
            _ => 1.0,
        })
        .collect();
    for (b, s) in outflows.iter().zip(&splits) {
        if !(s.is_finite() && *s > 0.0 && *s <= 1.0) {
            v.push(Issue::error(node.child(&b.name), format!("boundary \"{}\": the split of a flow-split outlet is a fraction above 0 and at most 1", b.name)).rule("boundary.outflow_split"));
        }
    }
    let total: f64 = splits.iter().sum();
    if outflows.len() > 1 && (total - 1.0).abs() > 1e-6 && splits.iter().all(|s| s.is_finite()) {
        let n = outflows.len() as f64;
        let mut issue = Issue::error(node.clone(), format!("the splits of the flow-split outlets of region \"{}\" add up to {total:.3}: they must add up to 1, as the outflow is shared between them", r.name)).rule("boundary.outflow_splits_sum");
        // equal shares is a fix that is always right to offer
        if let Some(first) = outflows.first() {
            issue = issue.fix(format!("Share equally ({:.3} each)", 1.0 / n), "boundary.set", json!({"region": r.name, "name": first.name, "kind": {"type": "outflow", "split": 1.0 / n}}));
        }
        v.push(issue);
    }
    if !outflows.is_empty() && r.boundaries.iter().any(|b| matches!(b.kind, BoundaryKind::Outlet { .. })) {
        v.push(
            Issue::warning(
                node.clone(),
                format!("region \"{}\" has a flow-split outlet and a pressure outlet: an outflow cannot be mixed with pressure boundaries (the pressure outlet fixes the flow through it, so the split is only of what is left); use pressure outlets alone, or flow-split outlets alone", r.name),
            )
            .rule("boundary.outflow_with_pressure"),
        );
    }
    if outflows.len() == 1 && splits[0] < 1.0 - 1e-6 && !r.boundaries.iter().any(|b| matches!(b.kind, BoundaryKind::Outlet { .. })) {
        v.push(
            Issue::warning(node.child(&outflows[0].name), format!("boundary \"{}\" is the only flow-split outlet and has a split below 1; everything that comes in leaves through it", outflows[0].name))
                .rule("boundary.outflow_splits_sum")
                .fix("Set the split to 1", "boundary.set", json!({"region": r.name, "name": outflows[0].name, "kind": {"type": "outflow", "split": 1.0}})),
        );
    }
    for b in r.boundaries.iter() {
        v.extend(boundary_issues(r, b, &node.child(&b.name)));
    }
    v
}

/// The outlets of region `r` that nothing gives the temperature of what comes in through. With no inlet, all that comes in
/// comes through the outlets, and without a temperature it is as warm as the fluid inside beside it: a room with a heater
/// never gets cooler air.
pub fn unsaid_temperatures(r: &Region, c: &Continuum, node: &NodePath) -> Vec<Issue> {
    let one_fluid = c.equation_of_state.is_constant_density() && !c.free_surface() && c.eulerian.is_none();
    let Some(e) = c.energy.as_ref().filter(|_| one_fluid) else { return vec![] };
    let there: Vec<&Boundary> = r.boundaries.iter().filter(|b| !b.surfaces.is_empty()).collect();
    let open: Vec<&Boundary> = there.iter().copied().filter(|b| matches!(b.kind, BoundaryKind::Outlet { .. }) && b.backflow == Backflow::Normal).collect();
    if there.iter().any(|b| b.kind.lets_flow_in()) || open.iter().any(|b| b.thermal.is_some()) {
        return vec![];
    }
    let celsius = ((e.initial_temperature - 273.15) * 100.0).round() / 100.0;
    let given = json!(ThermalBc::Temperature { value: e.initial_temperature });
    open.iter()
        .map(|b| {
            Issue::warning(node.child(&b.name), format!("region \"{}\" has no inlet: what comes in comes through its outlets, and nothing says how warm it is. Through \"{}\" it is as warm as the fluid inside beside it", r.name, b.name))
                .rule("boundary.opening_temperature")
                .fix(format!("Let it in at {celsius} °C, the starting temperature"), "boundary.thermal", json!({"region": r.name, "name": b.name, "thermal": given}))
                .hint("Give the outlet the temperature of the surroundings (boundary.thermal): it is that of what comes in there. What leaves takes its own along.")
        })
        .collect()
}

/// The checks of the backflow and target mass flow of boundary `b`.
fn boundary_issues(r: &Region, b: &Boundary, bn: &NodePath) -> Vec<Issue> {
    let mut v = Vec::new();
    let outlet = matches!(b.kind, BoundaryKind::Outlet { .. });
    if !b.backflow.is_default() && !outlet {
        v.push(
            Issue::warning(bn.clone(), format!("boundary \"{}\" has a backflow setting but is not a pressure outlet; it is ignored", b.name))
                .rule("boundary.backflow_kind")
                .fix("Back to normal", "boundary.backflow", json!({"region": r.name, "name": b.name, "backflow": "normal"})),
        );
    }
    if let Some(m) = b.target_mass_flow {
        if !outlet {
            v.push(
                Issue::warning(bn.clone(), format!("boundary \"{}\" has a target mass flow but is not a pressure outlet; it is ignored", b.name))
                    .rule("boundary.target_mass_flow_kind")
                    .fix("Remove the target", "boundary.target_mass_flow", json!({"region": r.name, "name": b.name, "target_mass_flow": null})),
            );
        } else if !(m.is_finite() && m > 0.0) {
            v.push(Issue::error(bn.clone(), format!("boundary \"{}\": the target mass flow must be above zero (kg/s)", b.name)).rule("boundary.target_mass_flow"));
        } else if r.boundaries.iter().filter(|o| matches!(o.kind, BoundaryKind::Outlet { .. })).count() == 1
            && r.boundaries.iter().any(|o| matches!(o.kind, BoundaryKind::Inlet { .. }))
        {
            v.push(
                Issue::warning(bn.clone(), format!("boundary \"{}\" is the only pressure outlet: the inlets decide how much flow goes through it, so its target mass flow can only be reached when it matches them", b.name))
                    .rule("boundary.target_mass_flow_only_outlet"),
            );
        }
    }
    v
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::setup::{material, templates::wind_tunnel, Setup};

    #[test]
    fn backflow_default_is_normal_and_not_written() {
        assert!(Backflow::default().is_default());
        assert_eq!(serde_json::to_value(Backflow::Prevent).unwrap(), json!("prevent"));
        assert_eq!(Backflow::ALL.map(|b| b.id()), ["normal", "prevent"]);
    }

    fn edit(s: &mut Setup, command: &str, mut params: serde_json::Value) {
        params["command"] = json!(command);
        s.apply(serde_json::from_value(params).unwrap()).unwrap();
    }

    /// Air comes into a room with openings only through its outlets. The case says that nothing gives its temperature, at every
    /// outlet that lets it in, until one of them does.
    #[test]
    fn a_room_without_an_inlet_says_that_nothing_gives_the_temperature_of_what_comes_in() {
        let said = |s: &Setup| s.issues().into_iter().filter(|i| i.rule == "boundary.opening_temperature").collect::<Vec<_>>();
        let mut s = wind_tunnel("room.stl".into(), 1.0, 2.0, material("Air").unwrap());
        edit(&mut s, "energy.set", json!({"physics": "Fluid", "energy": {"initial_temperature": 291.15}}));
        assert_eq!(said(&s), [], "it comes in through the inlet");
        edit(&mut s, "boundary.type", json!({"region": "Tunnel", "name": "Inlet", "type": "outlet"}));
        let both = said(&s);
        assert_eq!(both.iter().map(|i| i.node.0.rsplit('/').next().unwrap()).collect::<Vec<_>>(), ["Inlet", "Outlet"]);
        let fix = both[1].fix.clone().unwrap();
        assert_eq!((fix.label.as_str(), &fix.params["thermal"]), ("Let it in at 18 °C, the starting temperature", &json!({"type": "temperature", "value": 291.15})));
        let mut given = s.clone();
        edit(&mut given, &fix.command, fix.params);
        assert_eq!(said(&given), [], "one is enough");
        // an outlet that lets nothing in has nothing to say
        edit(&mut s, "boundary.backflow", json!({"region": "Tunnel", "name": "Inlet", "backflow": "prevent"}));
        assert_eq!(said(&s).len(), 1);
        edit(&mut s, "boundary.backflow", json!({"region": "Tunnel", "name": "Outlet", "backflow": "prevent"}));
        assert_eq!(said(&s), []);
        // nor has a gas, which comes in as it is inside, or a room without heat
        let mut gas = given.clone();
        edit(&mut gas, "boundary.thermal", json!({"region": "Tunnel", "name": "Outlet", "thermal": null}));
        assert_eq!(said(&gas).len(), 2);
        edit(&mut gas, "physics.set", json!({"name": "Fluid", "equation_of_state": {"type": "ideal_gas"}}));
        assert_eq!(said(&gas), []);
        s = given;
        s.physics.get_mut(0).unwrap().energy = None;
        assert_eq!(said(&s), []);
    }
}
