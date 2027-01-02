// SPDX-License-Identifier: AGPL-3.0-or-later
//! More fluids on a free surface: oil between water and air, two liquids released together
//! ("VOF multiphase" with three or more phases in STAR-CCM+, the VOF model with more than two
//! Eulerian phases in Fluent). The free-surface phases of the physics stay the heaviest fluid
//! (the liquid) and the lightest (the gas); the fluids listed here go in between, each a phase
//! of its own with its own volume fraction, none mixing with another.
//!
//! What a user has to get right:
//! * The liquid of the phases is the heaviest fluid and the gas the lightest: inlets bring the
//!   liquid, outlets let the gas in, and a calm sea outside an opening is the liquid below its
//!   level and the gas above.
//! * Where each fluid starts: a layer between two heights (measured against gravity, like the
//!   calm-water level) or a box. They are placed in order over the calm water (the liquid below
//!   its level) and the gas; a later one goes over an earlier one where they overlap, and ones
//!   that only meet inside a cell share it exactly.
//! * Interfaces need cells: the volume-of-fluid method keeps an interface about two cells
//!   thick, so a layer needs several cells across it, and close densities (oil on water) give
//!   slow interfacial waves that need long runs (see the advisor rules `bp.multiphase.*`).
//!
//! The solver side is `fluidcraft_fv::vof::multi`; its documentation has the transport scheme
//! and its sources.

use crate::issue::{Issue, NodePath};
use crate::setup::{Body, BodyMotion, BoundaryKind, Continuum, Initial, Phases, Setup};
use crate::units::In;
use serde::{Deserialize, Serialize};
use serde_json::json;

/// The gas a one-fluid physics gets when more fluids switch its free surface on.
pub const DEFAULT_GAS: &str = "Air";

/// Where a fluid starts.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case", tag = "type")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum StartRegion {
    /// Between two heights, m, measured against gravity like the calm-water level (z without
    /// gravity): a layer across the whole domain.
    Layer { from: f64, to: f64 },
    /// An axis-aligned box between two corners, m.
    Box { min: [f64; 3], max: [f64; 3] },
}

impl StartRegion {
    pub fn label(&self) -> String {
        match self {
            StartRegion::Layer { from, to } => format!("layer from {} to {}", In(*from, "m"), In(*to, "m")),
            StartRegion::Box { min, max } => format!("box from {min:?} m to {max:?} m"),
        }
    }
}

/// One fluid's start ("Initial volume fraction" of a phase; "Patch" in Fluent).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct PhaseStart {
    /// The fluid's material: the liquid, the gas or one of the fluids in between.
    pub material: String,
    pub region: StartRegion,
}

/// More fluids on the free surface of a physics. See the module documentation.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct Multiphase {
    /// The materials of the fluids between the liquid and the gas, each a phase of its own.
    pub fluids: Vec<String>,
    /// Where the fluids start, in order: a later one goes over an earlier one where they
    /// overlap.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub start: Vec<PhaseStart>,
}

impl Multiphase {
    /// One more fluid, `fluid`, starting as a layer from `from` to `to` m.
    pub fn layer(fluid: &str, from: f64, to: f64) -> Multiphase {
        Multiphase { fluids: vec![fluid.into()], start: vec![PhaseStart { material: fluid.into(), region: StartRegion::Layer { from, to } }] }
    }

    /// What is wrong with the settings on their own (not against the case), if anything.
    pub fn problem(&self) -> Option<String> {
        if let Some(f) = self.fluids.iter().find(|f| f.trim().is_empty()) {
            return Some(format!("a fluid needs a material name, not \"{f}\""));
        }
        for (i, f) in self.fluids.iter().enumerate() {
            if self.fluids[..i].contains(f) {
                return Some(format!("{f} is listed twice: each fluid is one phase"));
            }
        }
        for s in &self.start {
            match s.region {
                StartRegion::Layer { from, to } if !(from.is_finite() && to.is_finite() && from < to) => {
                    return Some(format!("the layer of {} must go from a lower height to a higher one (m)", s.material));
                }
                StartRegion::Box { min, max } if !(0..3).all(|i| min[i].is_finite() && max[i].is_finite() && min[i] < max[i]) => {
                    return Some(format!("the box of {} needs a lower corner below its upper corner in x, y and z (m)", s.material));
                }
                _ => {}
            }
        }
        None
    }

    /// Every fluid of a physics with free-surface phases `liquid` and `gas`, in the solver's
    /// order: the liquid, the fluids in between, the gas.
    pub fn all(&self, liquid: &str, gas: &str) -> Vec<String> {
        std::iter::once(liquid.to_string()).chain(self.fluids.iter().cloned()).chain(std::iter::once(gas.to_string())).collect()
    }
}

/// Issues of a physics with more fluids (none without).
pub fn issues(setup: &Setup, c: &Continuum) -> Vec<Issue> {
    let mut v = vec![];
    let Some(mp) = &c.multiphase else { return v };
    let node = NodePath::new(&["physics", &c.name, "multiphase"]);
    let off = json!({"physics": c.name, "multiphase": null});
    if let Some(p) = mp.problem() {
        v.push(Issue::error(node.clone(), p).rule("multiphase.invalid"));
    }
    let (liquid, gas) = match &c.phases {
        Phases::FreeSurface { liquid, gas, .. } => (liquid.clone(), gas.clone()),
        Phases::Single { material } => {
            v.push(Issue::error(node.clone(), format!("more fluids go on a free surface, but this physics has one fluid ({material})")).rule("multiphase.free_surface").fix(
                format!("Make the phases {material} and {DEFAULT_GAS}"),
                "physics.set",
                json!({"name": c.name, "phases": {"type": "free_surface", "liquid": material, "gas": DEFAULT_GAS}}),
            ));
            return v;
        }
    };
    if mp.fluids.is_empty() {
        v.push(Issue::warning(node.clone(), "no fluids between the liquid and the gas: this is a plain free surface").rule("multiphase.empty").fix(
            "Switch more fluids off",
            "multiphase.set",
            off.clone(),
        ));
    }
    let density = |name: &str| setup.material(name).map(|m| m.density);
    for f in &mp.fluids {
        if f == &liquid || f == gas.as_str() {
            v.push(
                Issue::error(node.clone(), format!("{f} is already the {} of the free surface: list only the fluids in between", if f == &liquid { "liquid" } else { "gas" }))
                    .rule("multiphase.duplicate"),
            );
        } else if density(f).is_none() {
            v.push(
                Issue::error(
                    node.clone(),
                    format!("material \"{f}\" is not defined: add it under materials with its density and viscosity (an oil, for example: about 850–950 kg/m³)"),
                )
                .rule("multiphase.material_unknown"),
            );
        }
    }
    // the liquid the heaviest, the gas the lightest
    if let (Some(rl), Some(rg)) = (density(&liquid), density(&gas)) {
        let known: Vec<(&String, f64)> = mp.fluids.iter().filter_map(|f| density(f).map(|r| (f, r))).collect();
        if let Some((f, r)) = known.iter().find(|(_, r)| *r > rl) {
            v.push(
                Issue::error(
                    node.clone(),
                    format!(
                        "{f} ({r} kg/m³) is heavier than the liquid {liquid} ({rl} kg/m³): the liquid of the phases must be the heaviest fluid, as inlets and calm seas bring it"
                    ),
                )
                .rule("multiphase.order")
                .fix(
                    format!("Make {f} the liquid and {liquid} a fluid in between"),
                    "multiphase.set",
                    json!({"physics": c.name, "multiphase": swapped(mp, f, &liquid), "liquid": f}),
                ),
            );
        }
        if let Some((f, r)) = known.iter().find(|(_, r)| *r < rg) {
            v.push(
                Issue::error(
                    node.clone(),
                    format!("{f} ({r} kg/m³) is lighter than the gas {gas} ({rg} kg/m³): the gas of the phases must be the lightest fluid, as outlets let it in"),
                )
                .rule("multiphase.order")
                .fix(
                    format!("Make {f} the gas and {gas} a fluid in between"),
                    "multiphase.set",
                    json!({"physics": c.name, "multiphase": swapped(mp, f, &gas), "gas": f}),
                ),
            );
        }
    }
    let all = mp.all(&liquid, &gas);
    for s in &mp.start {
        if !all.contains(&s.material) {
            v.push(
                Issue::error(node.clone(), format!("{} starts in a {}, but it is not one of the fluids ({})", s.material, s.region.label(), all.join(", ")))
                    .rule("multiphase.start_material"),
            );
        }
    }
    for f in &mp.fluids {
        if !mp.start.iter().any(|s| &s.material == f) {
            v.push(
                Issue::warning(node.clone(), format!("{f} starts nowhere and no boundary brings it in: give it a layer or a box to start in")).rule("multiphase.start_none").fix(
                    format!("Start {f} in a layer above the calm water"),
                    "multiphase.set",
                    json!({"physics": c.name, "multiphase": with_layer(mp, f, c)}),
                ),
            );
        }
    }
    if c.cavitation.is_some() {
        v.push(
            Issue::error(node.clone(), "more fluids and cavitation do not go together yet: cavitation turns the liquid into its vapour, the gas")
                .rule("multiphase.cavitation")
                .fix("Switch cavitation off", "cavitation.set", json!({"physics": c.name, "cavitation": null})),
        );
    }
    if c.waves.is_some() {
        v.push(Issue::error(node.clone(), "waves do not go with more fluids yet: wave theory knows one liquid under one gas").rule("multiphase.waves").fix(
            "Remove the waves",
            "waves.set",
            json!({"physics": c.name, "waves": null}),
        ));
    }
    // (an ideal gas needs its heat: `physics.ideal_gas` comes first)
    if c.energy.is_some() && c.equation_of_state.is_constant_density() {
        v.push(Issue::error(node.clone(), "heat is not available with more fluids yet: every fluid would need its own heat properties").rule("multiphase.energy").fix(
            "Switch heat off",
            "energy.set",
            json!({"physics": c.name, "energy": null}),
        ));
    }
    let used = setup.regions.iter().any(|r| r.physics == c.name);
    if used {
        if let Some(b) = setup.bodies.iter().find(|b| matches!(b.motion, BodyMotion::Free { .. })) {
            let fixed = Body { motion: BodyMotion::Fixed, provenance: Default::default(), ..b.clone() };
            v.push(
                Issue::error(NodePath::new(&["bodies", &b.name]), format!("body {} is free to move, which more fluids do not support yet (the mesh would move with it)", b.name))
                    .rule("multiphase.moving_body")
                    .fix("Hold the body fixed", "body.set", json!({"body": fixed})),
            );
        }
    }
    for r in setup.regions.iter().filter(|r| r.physics == c.name) {
        for b in r.boundaries.iter().filter(|b| matches!(b.kind, BoundaryKind::WaveInlet)) {
            v.push(
                Issue::error(NodePath::new(&["regions", &r.name, &b.name]), "a wave inlet needs waves, which more fluids do not support yet: use an inlet or a calm sea")
                    .rule("multiphase.wave_inlet")
                    .fix(
                        "Make it a calm sea",
                        "boundary.set",
                        json!({"region": r.name, "name": b.name, "kind": {"type": "calm_sea", "level": calm_level(c).unwrap_or(0.0), "pressure": 0.0}}),
                    ),
            );
        }
    }
    v
}

fn calm_level(c: &Continuum) -> Option<f64> {
    match c.initial {
        Initial::CalmWater { level } => Some(level),
        _ => None,
    }
}

/// `mp` with `fluid` taken out of the fluids in between and `other` put in its place.
fn swapped(mp: &Multiphase, fluid: &str, other: &str) -> Multiphase {
    let mut x = mp.clone();
    for f in x.fluids.iter_mut() {
        if f == fluid {
            *f = other.to_string();
        }
    }
    x
}

/// `mp` with `fluid` starting in a 0.1 m layer on the calm water (or from height 0).
fn with_layer(mp: &Multiphase, fluid: &str, c: &Continuum) -> Multiphase {
    let mut x = mp.clone();
    let from = calm_level(c).unwrap_or(0.0);
    x.start.push(PhaseStart { material: fluid.into(), region: StartRegion::Layer { from, to: from + 0.1 } });
    x
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::setup::{material, templates::wind_tunnel, Material, SetupEdit};

    fn rules(s: &Setup) -> Vec<String> {
        issues(s, s.physics.by_name("Fluid").unwrap()).into_iter().map(|i| i.rule).collect()
    }

    /// Apply the fix of the first issue with rule `rule`, as the command layer does.
    fn apply_fix(s: &mut Setup, rule: &str) {
        let i = issues(s, s.physics.by_name("Fluid").unwrap()).into_iter().find(|i| i.rule == rule).unwrap();
        let f = i.fix.unwrap();
        let mut j = f.params;
        j["command"] = json!(f.command);
        s.apply(serde_json::from_value::<SetupEdit>(j).unwrap()).unwrap();
    }

    #[test]
    fn more_fluids_through_the_command_and_the_checks() {
        let mut s = wind_tunnel("tank.stl".into(), 1.0, 1.0, material("Water").unwrap());
        let set = |m: Option<Multiphase>| SetupEdit::SetMultiphase { physics: "Fluid".into(), multiphase: m, liquid: None, gas: None };
        // on a one-fluid physics: its material under air
        s.apply(set(Some(Multiphase::layer("Oil", 0.3, 0.6)))).unwrap();
        let p = s.physics.by_name("Fluid").unwrap();
        assert!(matches!(&p.phases, Phases::FreeSurface { liquid, gas, .. } if liquid == "Water" && gas == "Air"));
        assert!(rules(&s).contains(&"multiphase.material_unknown".to_string()), "{:?}", rules(&s));
        let oil = Material { name: "Oil".into(), density: 850.0, viscosity: 0.03, thermal: None, sutherland: None, vapour_pressure: None, non_newtonian: None, phase_change: None, laws: Default::default(), provenance: Default::default() };
        s.apply(SetupEdit::AddMaterial { material: oil.clone() }).unwrap();
        assert!(rules(&s).is_empty(), "{:?}", rules(&s));
        // a fluid heavier than the liquid: the fix makes it the liquid
        let brine = Material { name: "Brine".into(), density: 1200.0, ..oil };
        s.apply(SetupEdit::AddMaterial { material: brine }).unwrap();
        let mut two = Multiphase::layer("Oil", 0.3, 0.6);
        two.fluids.push("Brine".into());
        two.start.push(PhaseStart { material: "Brine".into(), region: StartRegion::Layer { from: 0.0, to: 0.1 } });
        s.apply(set(Some(two))).unwrap();
        assert!(rules(&s).contains(&"multiphase.order".to_string()));
        apply_fix(&mut s, "multiphase.order");
        let p = s.physics.by_name("Fluid").unwrap();
        assert!(matches!(&p.phases, Phases::FreeSurface { liquid, .. } if liquid == "Brine"));
        assert_eq!(p.multiphase.as_ref().unwrap().fluids, ["Oil", "Water"]);
        // the water, the liquid before, starts nowhere now (the run starts with a uniform velocity)
        assert_eq!(rules(&s), ["multiphase.start_none"]);
        // a fluid with no start gets one from the fix
        s.apply(set(Some(Multiphase { fluids: vec!["Oil".into(), "Water".into()], start: vec![] }))).unwrap();
        assert_eq!(rules(&s).iter().filter(|r| *r == "multiphase.start_none").count(), 2);
        apply_fix(&mut s, "multiphase.start_none");
        apply_fix(&mut s, "multiphase.start_none");
        assert!(rules(&s).is_empty(), "{:?}", rules(&s));
        // a body that is free to move is held where it is, the rest of it as it was
        let hull = json!({"name": "Hull", "surfaces": ["tank/hull"], "mass": 10.0, "cg": [0.0, 0.0, 0.5], "inertia": [1.0, 1.0, 1.0],
                          "motion": {"type": "free", "dofs": [false, false, true, false, true, false]}});
        s.apply(serde_json::from_value(json!({"command": "body.add", "body": hull})).unwrap()).unwrap();
        assert_eq!(rules(&s), ["multiphase.moving_body"]);
        apply_fix(&mut s, "multiphase.moving_body");
        assert!(rules(&s).is_empty(), "{:?}", rules(&s));
        let b = s.bodies.by_name("Hull").unwrap();
        assert_eq!((b.motion.clone(), b.mass, b.cg), (BodyMotion::Fixed, 10.0, [0.0, 0.0, 0.5]));
        // bad settings are refused with the reason; off keeps the free surface
        assert!(s.apply(set(Some(Multiphase::layer("Oil", 1.0, 0.0)))).unwrap_err().contains("lower height"));
        s.apply(set(None)).unwrap();
        let p = s.physics.by_name("Fluid").unwrap();
        assert!(p.multiphase.is_none() && p.free_surface());
    }

    #[test]
    fn settings_on_their_own() {
        assert_eq!(Multiphase::layer("Oil", 0.3, 0.6).problem(), None);
        assert!(Multiphase::layer("Oil", 0.6, 0.3).problem().unwrap().contains("lower height"));
        let twice = Multiphase { fluids: vec!["Oil".into(), "Oil".into()], start: vec![] };
        assert!(twice.problem().unwrap().contains("twice"));
        let flat = Multiphase { fluids: vec!["Oil".into()], start: vec![PhaseStart { material: "Oil".into(), region: StartRegion::Box { min: [0.0; 3], max: [1.0, 0.0, 1.0] } }] };
        assert!(flat.problem().unwrap().contains("corner"));
        assert_eq!(Multiphase::layer("Oil", 0.3, 0.6).all("Water", "Air"), ["Water", "Oil", "Air"]);
        // the case contract's form
        let j = serde_json::to_value(Multiphase::layer("Oil", 0.3, 0.6)).unwrap();
        assert_eq!(j, json!({"fluids": ["Oil"], "start": [{"material": "Oil", "region": {"type": "layer", "from": 0.3, "to": 0.6}}]}));
        let back: Multiphase = serde_json::from_value(json!({"fluids": ["Oil"]})).unwrap();
        assert!(back.start.is_empty());
    }
}
