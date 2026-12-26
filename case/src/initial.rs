// SPDX-License-Identifier: AGPL-3.0-or-later
//! How the flow of a region starts, beyond a uniform velocity: from the inlets, or as
//! expressions of the position ("Initial Conditions" with a field function in STAR-CCM+, a
//! patch with an expression in Fluent), and the checks of both.
//!
//! A start given as expressions takes one per velocity component, in the language of the
//! parameters ([`crate::params`]): numbers with units, `+ - * / ^`, functions and constants,
//! with `x`, `y` and `z` the position in metres. `10 m/s * z / 2 m` is 10 m/s at z = 2 m; a
//! plain number is taken in m/s.

use crate::issue::{Issue, NodePath};
use crate::params::{describe_dim, parse, Expr};
use crate::setup::{BoundaryKind, Initial, Region, Setup};
use crate::units::{Dim, Quantity};
use serde_json::json;

/// The names of the position in a starting field's expressions.
pub const POSITION: [&str; 3] = ["x", "y", "z"];

/// What to write in a starting velocity's expressions.
pub const HINT: &str = "write each component as an expression of x, y and z (m) with units: 10 m/s * z / 2 m is 10 m/s at z = 2 m";

/// Points an expression is tried at for its unit: one where it has a value will do, as a
/// singular point such as the origin may have none.
const PROBES: [[f64; 3]; 3] = [[0.0; 3], [1.0, 1.0, 1.0], [0.37, -0.61, 1.93]];

/// [`HINT`] as a sentence.
fn hint() -> String {
    let mut h = format!("{HINT}.");
    h[..1].make_ascii_uppercase();
    h
}

/// A starting velocity given as three expressions of the position, read and checked.
#[derive(Clone, Debug)]
pub struct StartField {
    velocity: [Expr; 3],
}

impl StartField {
    /// Read the expressions of the X, Y and Z components: each must read, know no names but x,
    /// y and z, and be a speed (or a plain number, taken in m/s). Err: which one is wrong, why.
    pub fn new(velocity: &[String; 3]) -> Result<StartField, String> {
        let mut out = Vec::with_capacity(3);
        for (text, axis) in velocity.iter().zip(["X", "Y", "Z"]) {
            let what = format!("the starting velocity's {axis} component \"{text}\"");
            let e = parse(text).map_err(|e| format!("{what}: {e}"))?;
            let tries: Vec<_> = PROBES.iter().map(|p| e.eval(&|n| position(*p, n))).collect();
            let q = match tries.iter().find_map(|t| t.as_ref().ok()) {
                Some(q) => *q,
                None => return Err(format!("{what}: {}", tries[0].as_ref().err().map(ToString::to_string).unwrap_or_default())),
            };
            if q.dim != Dim::VELOCITY && q.dim != Dim::NONE {
                return Err(format!("{what} is {}, and a velocity is a speed; x, y and z are lengths in m", describe_dim(q.dim)));
            }
            out.push(e);
        }
        let [x, y, z]: [Expr; 3] = out.try_into().expect("three components");
        Ok(StartField { velocity: [x, y, z] })
    }

    /// The velocity at point `p` (m), m/s; NaN in a component without a value there.
    pub fn at(&self, p: [f64; 3]) -> [f64; 3] {
        self.velocity.clone().map(|e| e.eval(&|n| position(p, n)).map_or(f64::NAN, |q| q.si))
    }
}

/// Name `name` of an expression at point `p`: x, y or z, in m.
fn position(p: [f64; 3], name: &str) -> Result<Quantity, (String, String)> {
    match POSITION.iter().position(|x| *x == name) {
        Some(i) => Ok(Quantity { si: p[i], dim: Dim::LENGTH }),
        None => Err((format!("\"{name}\" is not known in a starting velocity"), "x, y and z are the position (m); parameters cannot be used here yet, so write their values".into())),
    }
}

/// The velocity a region's flow starts with from its inlets: its first inlet's speed along its
/// direction (normal into the domain on the side of the domain it covers, when it is given so),
/// m/s; `None` without an inlet.
pub fn from_inlets(r: &Region) -> Option<[f64; 3]> {
    r.boundaries.iter().find_map(|b| match b.kind {
        BoundaryKind::Inlet { speed, .. } => Some(b.inflow_direction().unwrap_or([1.0, 0.0, 0.0]).map(|d| d * speed)),
        _ => None,
    })
}

/// How region `r` starts: its own start, else its physics'.
pub fn start_of<'a>(s: &'a Setup, r: &'a Region) -> Option<&'a Initial> {
    r.initial.as_ref().or_else(|| s.physics.by_name(&r.physics).map(|c| &c.initial))
}

/// Problems with how region `r` starts: its own expressions that do not read (a physics' are
/// checked with the physics), a start from the inlets of a region without one, and calm water
/// where there is no free surface.
pub fn issues(s: &Setup, r: &Region, node: &NodePath) -> Vec<Issue> {
    let mut v = vec![];
    let Some(start) = start_of(s, r) else { return v };
    let own = r.initial.is_some();
    // the command that changes the start where it is set: the region's own, or its physics'
    let (at, change) = if own { (node.clone(), "region.initial") } else { (NodePath::new(&["physics", &r.physics]), "physics.set") };
    let to = |i: Initial| if own { json!({"region": r.name, "initial": i}) } else { json!({"name": r.physics, "initial": i}) };
    let at_rest = to(Initial::Uniform { velocity: [0.0; 3] });
    match start {
        Initial::Field { velocity } if own => {
            if let Err(e) = StartField::new(velocity) {
                v.push(Issue::error(at, e).rule("initial.field").hint(hint()));
            }
        }
        Initial::FromInlets if from_inlets(r).is_none() => {
            v.push(
                Issue::warning(at, format!("the flow starts from the inlets, and region \"{}\" has none: it starts at rest", r.name))
                    .rule("initial.no_inlet")
                    .fix("Start at rest", change, at_rest),
            );
        }
        // (the Eulerian model stops at it, `eulerian.calm_water`)
        Initial::CalmWater { .. } if s.physics.by_name(&r.physics).is_some_and(|c| !c.free_surface() && c.eulerian.is_none()) => {
            let i = Issue::warning(at, format!("the start of region \"{}\" is calm water, and physics \"{}\" has no free surface: the level is ignored", r.name, r.physics))
                .rule("physics.calm_water_single");
            v.push(match from_inlets(r) {
                Some(_) => i.fix("Start from the inlets", change, to(Initial::FromInlets)),
                None => i.fix("Start at rest", change, at_rest),
            });
        }
        _ => {}
    }
    v
}

/// Problems with how a physics starts: expressions that do not read or are not speeds.
pub fn physics_issues(c: &crate::setup::Continuum, node: &NodePath) -> Vec<Issue> {
    match &c.initial {
        Initial::Field { velocity } => match StartField::new(velocity) {
            Err(e) => vec![Issue::error(node.clone(), e).rule("initial.field").hint(hint())],
            Ok(_) => vec![],
        },
        _ => vec![],
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::setup::templates::wind_tunnel;
    use crate::setup::{material, SetupEdit, StartTurbulence};

    fn field(x: &str, y: &str, z: &str) -> Result<StartField, String> {
        StartField::new(&[x.into(), y.into(), z.into()])
    }

    #[test]
    fn a_start_from_expressions_reads_the_position_in_metres() {
        let f = field("10 m/s * z / 2 m", "0", "-x * 1 m/s / 1 m + 3 km/h").unwrap();
        let v = f.at([2.0, 0.0, 1.0]);
        assert!((v[0] - 5.0).abs() < 1e-12 && v[1] == 0.0 && (v[2] - (-2.0 + 3.0 / 3.6)).abs() < 1e-12, "{v:?}");
        let e = field("2 * z", "0", "0").unwrap_err();
        assert!(e.contains("X component \"2 * z\" is a length"), "{e}");
        let e = field("0", "${U} * 2", "0").unwrap_err();
        assert!(e.contains("\"U\" is not known") && e.contains("Y component"), "{e}");
        assert!(field("0", "0", "3 +").unwrap_err().contains("Z component"));
        // no value at a point: NaN there, which the solver names; the origin may be one
        let f = field("1 m/s / (x - 1 m) * 1 m", "5 m/s * 1 m / z", "0").unwrap();
        assert!(f.at([1.0, 0.0, 1.0])[0].is_nan() && f.at([0.0, 0.0, 0.0])[1].is_nan());
        assert_eq!(f.at([0.0, 0.0, 2.0]), [-1.0, 2.5, 0.0]);
    }

    #[test]
    fn a_start_from_the_inlets_takes_the_first_inlet_and_is_checked() {
        let mut s = wind_tunnel("part.stl".into(), 1.0, 12.0, material("Air").unwrap());
        let r = s.regions.get(0).unwrap().clone();
        assert_eq!(from_inlets(&r), Some([12.0, 0.0, 0.0]));
        let start = |i: Initial| SetupEdit::SetPhysics { name: "Fluid".into(), time: None, turbulence: None, wall_treatment: None, gravity: None, gravity_off: false, phases: None, initial: Some(i), equation_of_state: None, reference_pressure: None };
        s.apply(start(Initial::FromInlets)).unwrap();
        assert!(s.issues().iter().all(|i| !i.rule.starts_with("initial.")), "{:?}", s.issues());
        // without an inlet it starts at rest, which the check says with a fix
        s.regions.0[0].boundaries.0.retain(|b| !matches!(b.kind, BoundaryKind::Inlet { .. }));
        let i = s.issues().into_iter().find(|i| i.rule == "initial.no_inlet").expect("no inlet");
        assert!(!i.is_error() && i.message.contains("starts at rest"), "{i:?}");
        let fix = i.fix.unwrap();
        assert_eq!((fix.command.as_str(), fix.params["initial"]["type"].as_str()), ("physics.set", Some("uniform")));
        // expressions that do not read are an error of the physics, and physics.set refuses them
        let bad = Initial::Field { velocity: ["2 * z".into(), "0".into(), "0".into()] };
        assert!(s.apply(start(bad.clone())).unwrap_err().contains("is a length"));
        s.physics.0[0].initial = bad;
        assert!(s.issues().iter().any(|i| i.rule == "initial.field" && i.is_error()));
    }

    /// Calm water needs a free surface: one fluid is told so, and its fix gives it a start it has.
    #[test]
    fn calm_water_without_a_free_surface_is_said_where_the_start_is_set() {
        let said = |s: &Setup| s.issues().into_iter().find(|i| i.rule == "physics.calm_water_single");
        let calm = Initial::CalmWater { level: 0.5 };
        let mut s = wind_tunnel("part.stl".into(), 1.0, 12.0, material("Water").unwrap());
        assert!(said(&s).is_none());
        // the region's own start hides its physics'
        s.physics.0[0].initial = calm.clone();
        s.regions.0[0].initial = Some(Initial::FromInlets);
        assert!(said(&s).is_none(), "{:?}", said(&s));
        for own in [false, true] {
            s.regions.0[0].initial = own.then(|| calm.clone());
            let i = said(&s).expect("no free surface");
            assert_eq!(i.node.0, if own { "regions/Tunnel" } else { "physics/Fluid" });
            let fix = i.fix.unwrap();
            assert_eq!(fix.label, "Start from the inlets");
            let mut j = fix.params.clone();
            j["command"] = json!(fix.command);
            s.apply(serde_json::from_value(j).unwrap()).unwrap();
            assert!(said(&s).is_none());
            assert_eq!(start_of(&s, &s.regions.0[0]), Some(&Initial::FromInlets));
        }
        // without an inlet to start from: at rest
        s.regions.0[0].initial = Some(calm);
        s.regions.0[0].boundaries.0.retain(|b| !matches!(b.kind, BoundaryKind::Inlet { .. }));
        assert_eq!(said(&s).unwrap().fix.unwrap().label, "Start at rest");
    }

    #[test]
    fn a_region_starts_its_own_way_with_the_pressure_and_turbulence_of_its_physics() {
        let mut s = wind_tunnel("part.stl".into(), 1.0, 12.0, material("Air").unwrap());
        let own = Initial::Field { velocity: ["12 m/s * z / 1 m".into(), "0".into(), "0".into()] };
        s.apply(SetupEdit::SetRegionInitial { region: "Tunnel".into(), initial: Some(own.clone()) }).unwrap();
        let r = s.regions.get(0).unwrap();
        assert_eq!(start_of(&s, r), Some(&own));
        assert!(s.apply(SetupEdit::SetRegionInitial { region: "Tunnel".into(), initial: Some(Initial::Field { velocity: ["x".into(), "0".into(), "0".into()] }) }).is_err());
        assert!(s.apply(SetupEdit::SetRegionInitial { region: "Nope".into(), initial: None }).is_err());
        s.apply(SetupEdit::SetRegionInitial { region: "Tunnel".into(), initial: None }).unwrap();
        assert!(matches!(start_of(&s, s.regions.get(0).unwrap()), Some(Initial::Uniform { velocity }) if velocity[0] == 12.0));
        // the pressure and the turbulence it starts with
        let set = |pressure, turbulence, turbulence_from_inlet| SetupEdit::SetInitial { physics: "Fluid".into(), initial: None, pressure, turbulence, turbulence_from_inlet };
        s.apply(set(Some(250.0), Some(StartTurbulence { intensity: 0.05, viscosity_ratio: 20.0 }), false)).unwrap();
        let c = s.physics.get(0).unwrap();
        assert_eq!((c.initial_pressure, c.initial_turbulence), (250.0, Some(StartTurbulence { intensity: 0.05, viscosity_ratio: 20.0 })));
        assert!(s.apply(set(Some(f64::NAN), None, false)).is_err());
        assert!(s.apply(set(None, Some(StartTurbulence { intensity: -0.1, viscosity_ratio: 20.0 }), false)).is_err());
        s.apply(set(None, None, true)).unwrap();
        assert_eq!(s.physics.get(0).unwrap().initial_turbulence, None, "the first inlet's again");
        // old files have neither; a case writes its pressure (for ƒx), and no turbulence of its own
        let mut j = serde_json::to_value(s.physics.get(0).unwrap()).unwrap();
        assert_eq!(j["initial_pressure"], 250.0);
        j.as_object_mut().unwrap().remove("initial_pressure");
        let c: crate::setup::Continuum = serde_json::from_value(j).unwrap();
        assert_eq!((c.initial_pressure, c.initial_turbulence), (0.0, None));
        let j = serde_json::to_value(&c).unwrap();
        assert!(j["initial_pressure"] == 0.0 && j.get("initial_turbulence").is_none(), "{j}");
        let j = serde_json::to_value(s.regions.get(0).unwrap()).unwrap();
        assert!(j.get("initial").is_none(), "{j}");
    }
}
