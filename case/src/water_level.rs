// SPDX-License-Identifier: AGPL-3.0-or-later
//! How high the water stands at the sides of a free-surface run, and what is wrong with sides that
//! do not know it.
//!
//! A velocity inlet lets the liquid in over its whole height, which suits a pipe that ends in a
//! tank. The upright side of a towing tank or a river needs a level ([`Boundary::water_level`]):
//! liquid below it and gas above, both at the inlet's speed. An outlet has one pressure from top to
//! bottom, which suits the open air (the top, an edge the water falls over); water that stands
//! against it runs out. The far end of a stream is a calm sea ([`BoundaryKind::CalmSea`]), which has
//! the pressure of still water outside.
//!
//! A wind tunnel that gets a free surface has an inlet and an outlet of the first kind and starts
//! full of air: every setting is allowed, and the answer is that of a tank which fills with water.
//! [`region_issues`] says so before the run, with the change that makes a stream of water and air.

use crate::issue::{Issue, NodePath};
use crate::setup::{inward_normal, unit, Boundary, BoundaryKind, Continuum, Initial, Phases, Region, Setup};
use crate::units::In;
use serde_json::json;

/// The liquid and the gas of a physics with a free surface; None for one fluid, and for a cavitating
/// flow, which fills the region.
fn liquid_and_gas(c: &Continuum) -> Option<(&str, &str)> {
    match &c.phases {
        Phases::FreeSurface { liquid, gas, .. } if c.cavitation.is_none() => Some((liquid, gas)),
        _ => None,
    }
}

/// A material's name inside a sentence: "Sea water" as "sea water", a name of its own as it is.
fn in_words(material: &str) -> String {
    match material {
        "Water" | "Sea water" | "Air" | "Water vapour" => material.to_lowercase(),
        _ => material.to_string(),
    }
}

/// A free surface whose liquid is not heavier than its gas, the two most likely chosen the wrong way round (called by
/// [`Setup::issues`] for every physics, tree node `node`). More fluids than two have a check of their own.
pub fn order_issue(setup: &Setup, c: &Continuum, node: &NodePath) -> Option<Issue> {
    let (liquid, gas) = liquid_and_gas(c).filter(|_| c.multiphase.is_none())?;
    let density = |name: &str| setup.material(name).map(|m| m.density);
    let (heavy, light) = (density(liquid)?, density(gas)?);
    let Phases::FreeSurface { compressible_gas, .. } = c.phases else { return None };
    (heavy <= light).then(|| {
        let swapped = Phases::FreeSurface { liquid: gas.into(), gas: liquid.into(), compressible_gas };
        Issue::warning(node.clone(), format!("the liquid of the free surface, {liquid} ({heavy} kg/m³), is not heavier than its gas, {gas} ({light} kg/m³): the two look swapped"))
            .rule("physics.phases_order")
            .fix("Swap the two", "physics.set", json!({"name": c.name, "phases": swapped}))
    })
}

/// Whether boundary `b` covers a whole upright side of the region: a side of its box that gravity runs
/// along. (An imported mesh has surfaces of its own instead, which only the mesh knows the shape of.)
fn upright_side(setup: &Setup, c: &Continuum, b: &Boundary) -> bool {
    let up = c.gravity.and_then(unit).unwrap_or([0.0, 0.0, -1.0]);
    setup.mesh_surfaces.is_empty() && b.surfaces.iter().filter_map(|s| inward_normal(s)).any(|n| (n[0] * up[0] + n[1] * up[1] + n[2] * up[2]).abs() < 0.5)
}

/// Problems with where the water stands in region `r` (tree node `node`): a run that starts without
/// water, an inlet on an upright side that lets water in above the water the run starts with, an
/// outlet it runs out through, and a level that nothing reads (called by [`Setup::issues`] for every
/// region).
pub fn region_issues(setup: &Setup, r: &Region, node: &NodePath) -> Vec<Issue> {
    let mut v = vec![];
    let Some(c) = setup.physics.by_name(&r.physics) else { return v };
    let fluids = liquid_and_gas(c);
    for b in r.boundaries.iter() {
        let Some(level) = b.water_level else { continue };
        let (at, name) = (node.child(&b.name), &b.name);
        let whole = json!({"region": r.name, "name": b.name, "level": null});
        let issue = if !level.is_finite() {
            Issue::error(at, format!("boundary \"{name}\": the water level is a height in metres, against gravity")).rule("boundary.water_level_invalid")
        } else if !matches!(b.kind, BoundaryKind::Inlet { .. }) {
            Issue::warning(at, format!("boundary \"{name}\" has a water level but is not a velocity inlet; it is ignored")).rule("boundary.water_level_kind")
        } else if fluids.is_none() {
            let why = if c.cavitation.is_some() { "is cavitating and full of liquid" } else { "has no free surface" };
            Issue::warning(at, format!("inlet \"{name}\" has a water level, but physics \"{}\" {why}; it is ignored", c.name)).rule("boundary.water_level_unused")
        } else {
            continue;
        };
        v.push(issue.fix("Remove the water level", "boundary.water_level", whole));
    }
    let Some((liquid, gas)) = fluids.map(|(l, g)| (in_words(l), in_words(g))) else { return v };
    let upright = |b: &Boundary| upright_side(setup, c, b);
    let Some(Initial::CalmWater { level }) = crate::initial::start_of(setup, r) else {
        // more fluids, and waves, say themselves when they start nowhere
        if c.multiphase.is_some() || c.waves.is_some() {
            return v;
        }
        // a nozzle, or water that falls in from the top, fills a region that starts with air
        let brings = |b: &Boundary| matches!(b.kind, BoundaryKind::Inlet { .. } | BoundaryKind::CalmSea { .. });
        let stream = r.boundaries.iter().any(|b| matches!(b.kind, BoundaryKind::Inlet { .. }) && upright(b));
        if stream || !r.boundaries.iter().any(brings) {
            let what = if stream { format!("{liquid} pours in through the inlet and fills it") } else { format!("no boundary brings {liquid}") };
            let calm = json!({"type": "calm_water", "level": 0.0});
            let (at, command, params) = match r.initial {
                Some(_) => (node.clone(), "region.initial", json!({"region": r.name, "initial": calm})),
                None => (NodePath::new(&["physics", &c.name]), "physics.set", json!({"name": c.name, "initial": calm})),
            };
            v.push(
                Issue::warning(at, format!("the run starts with {gas} everywhere and no {liquid}: {what}"))
                    .rule("physics.starts_without_water")
                    .fix(format!("Start from calm {liquid} up to 0 m"), command, params)
                    .hint(format!("Give the level where the {liquid} stands (the start of the physics, in metres against gravity).")),
            );
        }
        return v;
    };
    for b in r.boundaries.iter().filter(|b| upright(b)) {
        let (at, name) = (node.child(&b.name), &b.name);
        match b.kind {
            BoundaryKind::Inlet { .. } if b.water_level.is_none() => v.push(
                Issue::warning(
                    at,
                    format!(
                        "{liquid} comes in over the whole height of inlet \"{name}\", also above the calm {liquid} at {level}, and fills the {gas} there",
                        level = In(*level, "m")
                    ),
                )
                .rule("boundary.inlet_water_everywhere")
                .fix(
                    format!("Let {liquid} in up to {level} and {gas} above", level = In(*level, "m")),
                    "boundary.water_level",
                    json!({"region": r.name, "name": b.name, "level": level}),
                )
                .hint(format!("That is a stream round the part, as in a towing tank. Leave it if the {liquid} is meant to pour in.")),
            ),
            BoundaryKind::Outlet { pressure } => v.push(
                Issue::warning(
                    at,
                    format!(
                        "the calm {liquid} at {level} runs out through outlet \"{name}\": its pressure is the same from top to bottom, so nothing holds the {liquid} back",
                        level = In(*level, "m")
                    ),
                )
                .rule("boundary.outlet_drains")
                .fix(
                    format!("Make it a calm sea at {level}", level = In(*level, "m")),
                    "boundary.set",
                    json!({"region": r.name, "name": b.name, "kind": {"type": "calm_sea", "level": level, "pressure": pressure}}),
                )
                .hint(format!("A calm sea has the pressure of still {liquid} outside, and a stream passes through it. Leave the outlet if the {liquid} is meant to run out.")),
            ),
            _ => {}
        }
    }
    v
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::setup::{material, templates::wind_tunnel, SetupEdit};

    fn found(s: &Setup) -> Vec<Issue> {
        let r = s.regions.get(0).unwrap();
        region_issues(s, r, &NodePath::new(&["regions", &r.name]))
    }

    fn rules(s: &Setup) -> Vec<String> {
        found(s).into_iter().map(|i| i.rule).collect()
    }

    /// Apply the fix of the first issue with rule `rule`, as the command layer does.
    fn apply_fix(s: &mut Setup, rule: &str) {
        let f = found(s).into_iter().find(|i| i.rule == rule).unwrap_or_else(|| panic!("no {rule}")).fix.unwrap();
        let mut j = f.params;
        j["command"] = json!(f.command);
        s.apply(serde_json::from_value::<SetupEdit>(j).unwrap()).unwrap();
    }

    fn tunnel_with_a_surface() -> Setup {
        let mut s = wind_tunnel("hull.stl".into(), 1.0, 2.0, material("Water").unwrap());
        s.physics.0[0].phases = Phases::FreeSurface { liquid: "Water".into(), gas: "Air".into(), compressible_gas: false };
        s.physics.0[0].gravity = Some([0.0, 0.0, -9.80665]);
        s
    }

    /// A wind tunnel that gets a free surface fills with water, and three fixes make it a stream of
    /// water and air.
    #[test]
    fn a_wind_tunnel_becomes_a_towing_tank_by_its_fixes() {
        let mut s = wind_tunnel("hull.stl".into(), 1.0, 2.0, material("Water").unwrap());
        assert!(rules(&s).is_empty(), "one fluid: {:?}", rules(&s));
        s = tunnel_with_a_surface();
        assert_eq!(rules(&s), ["physics.starts_without_water"]);
        apply_fix(&mut s, "physics.starts_without_water");
        s.physics.0[0].initial = Initial::CalmWater { level: 0.4 };
        assert_eq!(rules(&s), ["boundary.inlet_water_everywhere", "boundary.outlet_drains"]);
        assert!(s.issues().iter().any(|i| i.rule == "boundary.inlet_water_everywhere"), "the case's check has them");
        apply_fix(&mut s, "boundary.inlet_water_everywhere");
        apply_fix(&mut s, "boundary.outlet_drains");
        assert!(rules(&s).is_empty(), "{:?}", rules(&s));
        let r = s.regions.get(0).unwrap();
        assert_eq!(r.boundaries.by_name("Inlet").unwrap().water_level, Some(0.4));
        assert_eq!(r.boundaries.by_name("Outlet").unwrap().kind, BoundaryKind::CalmSea { level: 0.4, pressure: 0.0 });
    }

    /// What is meant to fill or to empty says nothing: water through the bottom or the top, a nozzle, a
    /// basin that opens upwards, and a mesh of its own, whose surfaces the case does not know.
    #[test]
    fn water_that_is_meant_to_pour_is_left_alone() {
        let on = |s: &mut Setup, name: &str, surface: &str| s.regions.0[0].boundaries.0.iter_mut().find(|b| b.name == name).unwrap().surfaces = vec![surface.into()];
        let mut s = tunnel_with_a_surface();
        on(&mut s, "Inlet", "Part/surface");
        on(&mut s, "Outlet", "domain/z+");
        assert!(rules(&s).is_empty(), "a nozzle fills it: {:?}", rules(&s));
        s.physics.0[0].initial = Initial::CalmWater { level: 0.0 };
        assert!(rules(&s).is_empty(), "{:?}", rules(&s));
        // gravity along the tunnel: the inlet is the top
        let mut s = tunnel_with_a_surface();
        s.physics.0[0].gravity = Some([9.80665, 0.0, 0.0]);
        s.physics.0[0].initial = Initial::CalmWater { level: 0.0 };
        assert!(rules(&s).is_empty(), "{:?}", rules(&s));
        let mut s = tunnel_with_a_surface();
        s.physics.0[0].initial = Initial::CalmWater { level: 0.0 };
        s.mesh_surfaces = vec!["inlet".into(), "outlet".into()];
        assert!(rules(&s).is_empty(), "{:?}", rules(&s));
        // no way in for water, and none at the start
        let mut s = tunnel_with_a_surface();
        s.regions.0[0].boundaries.0.retain(|b| b.name != "Inlet");
        assert_eq!(rules(&s), ["physics.starts_without_water"]);
    }

    /// A liquid lighter than its gas is said, and the fix swaps the two.
    #[test]
    fn a_liquid_lighter_than_its_gas_is_said() {
        let mut s = tunnel_with_a_surface();
        let order = |s: &Setup| s.issues().into_iter().find(|i| i.rule == "physics.phases_order");
        assert_eq!(order(&s), None);
        s.physics.0[0].phases = Phases::FreeSurface { liquid: "Air".into(), gas: "Water".into(), compressible_gas: false };
        let f = order(&s).expect("said").fix.unwrap();
        let mut j = f.params;
        j["command"] = json!(f.command);
        s.apply(serde_json::from_value::<SetupEdit>(j).unwrap()).unwrap();
        assert!(matches!(&s.physics.0[0].phases, Phases::FreeSurface { liquid, gas, .. } if liquid == "Water" && gas == "Air"));
        assert_eq!(order(&s), None);
    }

    /// The command takes a level for a velocity inlet only, a change of type drops it, and a level that
    /// nothing reads is said.
    #[test]
    fn the_level_belongs_to_a_velocity_inlet_under_a_free_surface() {
        let mut s = wind_tunnel("hull.stl".into(), 1.0, 2.0, material("Water").unwrap());
        let region = s.regions.get(0).unwrap().name.clone();
        let set = |name: &str, level: Option<f64>| SetupEdit::SetWaterLevel { region: region.clone(), name: name.into(), level };
        assert!(s.apply(set("Outlet", Some(0.0))).unwrap_err().contains("not a velocity inlet"));
        assert!(s.apply(set("Inlet", Some(f64::NAN))).is_err());
        s.apply(set("Inlet", Some(0.2))).unwrap();
        assert_eq!(rules(&s), ["boundary.water_level_unused"]);
        apply_fix(&mut s, "boundary.water_level_unused");
        assert!(rules(&s).is_empty());
        s.apply(set("Inlet", Some(0.2))).unwrap();
        let b = s.regions.0[0].boundaries.0.iter_mut().find(|b| b.name == "Inlet").unwrap();
        b.set_kind(BoundaryKind::Outlet { pressure: 0.0 });
        assert_eq!(b.water_level, None);
        // as a file may have it
        b.water_level = Some(0.1);
        assert_eq!(rules(&s), ["boundary.water_level_kind"]);
        let e: SetupEdit = serde_json::from_value(json!({"command": "boundary.water_level", "region": "Tunnel", "name": "Inlet", "level": 1.5})).unwrap();
        assert_eq!(e.id(), "boundary.water_level");
    }
}
