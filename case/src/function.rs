// SPDX-License-Identifier: AGPL-3.0-or-later
//! Boundary values that follow a function of the position and the time ("Given as: Function"; "Field
//! function" in STAR-CCM+, an expression or a user-defined function in Fluent): the parabola of a
//! developed laminar flow at an inlet, a wind that grows with the height, a pulsating speed, a wall
//! that is warmer at one end, the pressure of the water's weight on an outlet.
//!
//! A [`ValueFunction`] takes the place of one number of a boundary, with the field's name as
//! `value.list` gives it. It is an expression of the case's language ([`crate::params`]) with the
//! variables of [`VARIABLES`], so its units are checked when it is written, not when it runs, and the
//! case's parameters are in it as `${Name}` (or bare, where the name is no variable). One of the
//! variables is `value`, the number itself: `2 * value * (1 - (2 * radius / width)^2)` is a shape, and
//! the number stays what the mesh, the turbulence of an inlet and the advice go by, what an expression
//! or a parameter study changes, and what the shape is measured with.
//!
//! The expression is read with the parameters' values when a run starts ([`ValueFunction::read`]); the
//! solver then works it out at every face ([`Function::at`]): once when nothing in it changes with
//! time, else at the end of every time step. Boundaries without functions run exactly as before.

use crate::params::{self, Fast, Values};
use crate::setup::{Boundary, BoundaryKind, ScalarCondition, ThermalBc};
use crate::units::{Dim, Quantity};
use serde::{Deserialize, Serialize};
use std::sync::Arc;

/// The variables of a function: name, kind (None: that of the value it gives) and what it is.
pub const VARIABLES: [(&str, Option<Dim>, &str); 8] = [
    ("x", Some(Dim::LENGTH), "the X coordinate, m"),
    ("y", Some(Dim::LENGTH), "the Y coordinate, m"),
    ("z", Some(Dim::LENGTH), "the Z coordinate, m"),
    ("t", Some(Dim::TIME), "the time, s (0 in a steady run)"),
    ("radius", Some(Dim::LENGTH), "the distance from the middle of the surface, m"),
    ("edge", Some(Dim::LENGTH), "the distance from the edge of the surface along its walls, m (from any edge when it meets no wall)"),
    ("width", Some(Dim::LENGTH), "the hydraulic diameter of the surface, m: four times its area over the length of that edge; a round opening's diameter, twice the height of a flat channel"),
    ("value", None, "the number the function takes the place of"),
];

const TIME: usize = 3;
const EDGE: usize = 5;
const WIDTH: usize = 6;

/// The names of the [`VARIABLES`].
pub fn names() -> Vec<&'static str> {
    VARIABLES.iter().map(|v| v.0).collect()
}

/// Functions to start from, for what fits them: what it is, the function, and whether it is one for
/// the speed of an inlet, for a value over a surface, or for a value in time.
pub const EXAMPLES: [(&str, &str, Use); 9] = [
    ("Developed laminar flow in a round pipe", "2 * value * (1 - (2 * radius / width)^2)", Use::Speed),
    ("Developed laminar flow between two plates", "1.5 * value * (1 - (1 - 4 * edge / width)^2)", Use::Speed),
    ("Developed turbulent flow in a pipe (1/7 power)", "1.224 * value * (2 * edge / width)^(1 / 7)", Use::Speed),
    ("Wind that grows with the height", "value * (max(z, 0 m) / 10 m)^0.16", Use::Speed),
    ("Pulsating", "value * (1 + 0.5 * sin(2 * pi * 1 Hz * t))", Use::Time),
    ("Ramp up over the first second", "value * min(t / 1 s, 1)", Use::Time),
    ("On, then off", "t < 1 s ? value : 0 * value", Use::Time),
    ("Straight from one end to the other along X", "value * (1 + 0.1 * x / 1 m)", Use::Place),
    ("A warmer spot", "value + 20 K * exp(-(radius / 5 cm)^2)", Use::Warmth),
];

/// What a function of the [`EXAMPLES`] is for.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Use {
    /// The speed of a velocity inlet.
    Speed,
    /// Any value over a surface.
    Place,
    /// Any value in time.
    Time,
    /// A temperature.
    Warmth,
}

/// A number of a boundary that follows a function of the position and the time.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct ValueFunction {
    /// The number, as `value.list` names it: `speed`, `pressure`, `thermal.value`.
    pub field: String,
    /// The function: `2 * value * (1 - (2 * radius / width)^2)`.
    pub expression: String,
    #[serde(skip)]
    #[cfg_attr(feature = "schema", schemars(skip))]
    read: Read,
}

/// What a run read of an expression. The expression says all of it, so any two are alike.
#[derive(Clone, Debug, Default)]
struct Read(Option<Arc<Function>>);

impl PartialEq for Read {
    fn eq(&self, _: &Read) -> bool {
        true
    }
}

/// A function read with the case's parameters.
#[derive(Clone, Debug)]
pub struct Function {
    of: Fast,
}

/// Where a face is on its surface ([`VARIABLES`]), m.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Place {
    pub at: [f64; 3],
    pub radius: f64,
    pub edge: f64,
    pub width: f64,
}

impl Function {
    /// The value at a face at time `t`, in SI units; NaN or infinite where the function has none.
    pub fn at(&self, p: &Place, t: f64) -> f64 {
        // (the number itself is in the function already: it is read with it)
        self.of.at(&[p.at[0], p.at[1], p.at[2], t, p.radius, p.edge, p.width, f64::NAN])
    }

    /// Whether it changes with time.
    pub fn in_time(&self) -> bool {
        self.of.uses(TIME)
    }

    /// Whether it changes from place to place.
    pub fn in_place(&self) -> bool {
        (0..VARIABLES.len()).any(|i| i != TIME && i != WIDTH && self.of.uses(i))
    }

    /// Whether it asks for the edge of the surface (the distance to it, or the hydraulic diameter).
    pub fn needs_edge(&self) -> bool {
        self.of.uses(EDGE) || self.of.uses(WIDTH)
    }
}

impl ValueFunction {
    pub fn new(field: impl Into<String>, expression: impl Into<String>) -> ValueFunction {
        ValueFunction { field: field.into(), expression: expression.into(), read: Read::default() }
    }

    /// The function `expression` gives of a number of kind `dim` that is `value`, with the case's
    /// parameters; why it gives none.
    pub fn check(expression: &str, parameters: &Values, dim: Dim, value: f64) -> Result<Function, String> {
        let known = VARIABLES.map(|(name, kind, _)| (name, Quantity { si: if kind.is_none() { value } else { f64::NAN }, dim: kind.unwrap_or(dim) }));
        let (of, q) = parameters.function(expression, &known).map_err(|e| format!("\"{}\": {e}", expression.trim()))?;
        params::fits(q, Some(dim)).map_err(|e| format!("\"{}\": {e}", expression.trim()))?;
        Ok(Function { of })
    }

    /// Read the function with the case's parameters, as a run starts.
    pub fn read(&mut self, parameters: &Values, dim: Dim, value: f64) -> Result<(), String> {
        self.read = Read(Some(Arc::new(ValueFunction::check(&self.expression, parameters, dim, value)?)));
        Ok(())
    }

    /// The function, once read.
    pub fn function(&self) -> Result<&Arc<Function>, String> {
        self.read.0.as_ref().ok_or_else(|| format!("the function of {} is read when the run starts, and was not", self.field))
    }

    /// The case's parameters it uses.
    pub fn references(&self) -> Vec<String> {
        params::references_in(&self.expression, &names())
    }

    /// The parameter `old` is called `new` now. Whether it was in the function.
    pub fn rename_reference(&mut self, old: &str, new: &str) -> bool {
        let now = params::rename_reference_in(&self.expression, old, new, &names());
        let changed = now != self.expression;
        self.expression = now;
        changed
    }
}

/// The field of the value of scalar `name` on a boundary.
pub fn scalar_field(name: &str) -> String {
    format!("scalars.{name}.value")
}

/// What a function may change over: the whole surface, or time alone (the flow rate of an inlet is
/// one number for its surface).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Over {
    Surface,
    TimeOnly,
}

impl Boundary {
    /// The kind of the number `field`, the number itself and what a function of it may change over;
    /// `None` for a number that takes no function (or that the boundary does not have).
    pub fn takes_function(&self, field: &str) -> Option<(Dim, f64, Over)> {
        let of = |dim, value: f64| Some((dim, value, Over::Surface));
        match (field, &self.kind) {
            ("speed", BoundaryKind::Inlet { speed, .. }) => of(Dim::VELOCITY, *speed),
            ("pressure", BoundaryKind::Outlet { pressure }) => of(Dim::PRESSURE, *pressure),
            ("total_pressure", BoundaryKind::TotalPressureInlet { total_pressure, .. }) => of(Dim::PRESSURE, *total_pressure),
            ("mass_flow_rate", BoundaryKind::MassFlowInlet { mass_flow_rate, .. }) => Some((Dim::MASS_FLOW, *mass_flow_rate, Over::TimeOnly)),
            ("volume_flow_rate", BoundaryKind::VolumeFlowInlet { volume_flow_rate, .. }) => Some((Dim::VOLUME_FLOW, *volume_flow_rate, Over::TimeOnly)),
            ("thermal.value", k) if !matches!(k, BoundaryKind::Symmetry) => match self.thermal {
                Some(ThermalBc::Temperature { value }) => of(Dim::TEMPERATURE, value),
                Some(ThermalBc::HeatFlux { value }) => of(Dim::HEAT_FLUX, value),
                _ => None,
            },
            // (a scalar has a unit of its own, so its value is a plain number and its flux a speed)
            (f, k) if !matches!(k, BoundaryKind::Symmetry) => self.scalar_at(f).and_then(|c| of(if c.flux { Dim::VELOCITY } else { Dim::NONE }, c.value)),
            _ => None,
        }
    }

    /// The scalar condition whose value `field` is: `scalars.Smoke.value`, or by its place,
    /// `scalars.0.value`.
    fn scalar_at(&self, field: &str) -> Option<&ScalarCondition> {
        let name = field.strip_prefix("scalars.")?.strip_suffix(".value")?;
        self.scalars.iter().find(|c| c.scalar == name).or_else(|| self.scalars.get(name.parse::<usize>().ok()?))
    }

    /// `field` as a function keeps it: a scalar's value by the scalar's name, which stays when other
    /// scalars come and go.
    pub fn function_field(&self, field: &str) -> String {
        self.scalar_at(field).map_or_else(|| field.trim().to_string(), |c| scalar_field(&c.scalar))
    }

    /// The numbers of the boundary that take a function, as [`Boundary::takes_function`] names them.
    pub fn function_fields(&self) -> Vec<String> {
        const FIELDS: [&str; 6] = ["speed", "pressure", "total_pressure", "mass_flow_rate", "volume_flow_rate", "thermal.value"];
        let named = FIELDS.iter().map(|f| f.to_string());
        named.chain(self.scalars.iter().map(|c| scalar_field(&c.scalar))).filter(|f| self.takes_function(f).is_some()).collect()
    }

    /// The function the number `field` follows, if it follows one.
    pub fn function_of(&self, field: &str) -> Option<&ValueFunction> {
        let field = self.function_field(field);
        self.functions.iter().find(|f| f.field == field)
    }

    /// Let the number `field` follow the function `expression`, or be a number again (`None`). What
    /// else gave it (a table, a profile over the surface) goes.
    pub fn set_function(&mut self, field: &str, expression: Option<&str>) {
        let field = self.function_field(field);
        self.functions.retain(|f| f.field != field);
        let Some(e) = expression else { return };
        self.functions.push(ValueFunction::new(&field, e.trim()));
        match field.as_str() {
            "speed" => {
                self.tables.speed = None;
                self.profile = None;
                self.wind = None;
            }
            "thermal.value" => {
                self.tables.temperature = None;
                self.tables.temperature_profile = None;
            }
            _ => {}
        }
    }

    /// Take off the functions of numbers the boundary no longer has (its type changed, its wall is
    /// adiabatic now).
    pub fn drop_lost_functions(&mut self) {
        let lost: Vec<String> = self.functions.iter().filter(|f| self.takes_function(&f.field).is_none()).map(|f| f.field.clone()).collect();
        self.functions.retain(|f| !lost.contains(&f.field));
    }

    /// Read the functions with the case's parameters, as a run starts. The first that gives no value is
    /// the error, with what it is the function of.
    pub fn read_functions(&mut self, parameters: &Values) -> Result<(), String> {
        let mut functions = std::mem::take(&mut self.functions);
        let read = functions.iter_mut().try_for_each(|f| self.check_function(&f.field, &f.expression, parameters).map(|made| f.read = Read(Some(Arc::new(made)))));
        self.functions = functions;
        read
    }

    /// The function `expression` would give the number `field`; why it cannot.
    pub fn check_function(&self, field: &str, expression: &str, parameters: &Values) -> Result<Function, String> {
        let (dim, value, over) = self.takes_function(field).ok_or_else(|| format!("{field} takes no function here"))?;
        let made = ValueFunction::check(expression, parameters, dim, value).map_err(|e| format!("the function of {field}: {e}"))?;
        if over == Over::TimeOnly && made.in_place() {
            return Err(format!("the function of {field}: \"{}\" changes over the surface, and {field} is one number for all of it: write it with t alone, or give the inlet a speed", expression.trim()));
        }
        Ok(made)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::params::Parameter;
    use crate::setup::InletGiven;

    fn inlet(speed: f64) -> Boundary {
        Boundary { kind: BoundaryKind::Inlet { speed, direction: [1.0, 0.0, 0.0], given: InletGiven::Normal }, ..Boundary::default_wall("Pipe/Opening 1") }
    }

    fn at(radius: f64) -> Place {
        // a round opening 0.1 m wide
        Place { at: [0.0, radius, 0.0], radius, edge: 0.05 - radius, width: 0.1 }
    }

    #[test]
    fn a_function_is_a_shape_of_the_number() {
        let none = Values::of(&[]);
        let mut b = inlet(3.0);
        b.set_function("speed", Some("2 * value * (1 - (2 * radius / width)^2)"));
        assert!(b.functions[0].function().is_err(), "read when the run starts");
        b.read_functions(&none).unwrap();
        let f = b.functions[0].function().unwrap();
        assert!((f.at(&at(0.0), 0.0) - 6.0).abs() < 1e-12 && (f.at(&at(0.025), 0.0) - 4.5).abs() < 1e-12);
        assert!(!f.in_time() && f.in_place() && f.needs_edge());
        // the number changes, the shape stays
        if let BoundaryKind::Inlet { speed, .. } = &mut b.kind {
            *speed = 1.0;
        }
        b.read_functions(&none).unwrap();
        assert!((b.functions[0].function().unwrap().at(&at(0.0), 0.0) - 2.0).abs() < 1e-12);
    }

    #[test]
    fn functions_know_the_parameters_and_the_units() {
        let p = Values::of(&[Parameter::new("H", "0.05 m"), Parameter::new("t", "2 s")]);
        let mut b = inlet(3.0);
        b.set_function("speed", Some("value * (edge / H)^(1/7) * (t < ${t} ? t / ${t} : 1)"));
        b.read_functions(&p).unwrap();
        let f = b.functions[0].function().unwrap();
        assert!((f.at(&at(0.0), 1.0) - 1.5).abs() < 1e-12 && (f.at(&at(0.0), 9.0) - 3.0).abs() < 1e-12);
        assert!(f.in_time());
        assert_eq!(b.functions[0].references(), vec!["H", "t"]);
        assert!(b.functions[0].rename_reference("H", "radius") && b.functions[0].expression.contains("${radius}"), "a parameter called as a variable keeps its brackets");
        let fails = |b: &Boundary, field: &str, e: &str| b.check_function(field, e, &p).unwrap_err();
        assert!(fails(&b, "speed", "value * radius").contains("m²/s") || fails(&b, "speed", "value * radius").contains("viscosity"), "{}", fails(&b, "speed", "value * radius"));
        assert!(fails(&b, "speed", "2 * valu").contains("there is no parameter \"valu\""));
        assert!(fails(&b, "pressure", "value").contains("takes no function"));
        assert!(b.check_function("speed", "5 * (1 - (radius / 5 cm)^2)", &p).is_ok(), "a plain number is in SI units");
        let mut q = inlet(1.0);
        q.kind = BoundaryKind::MassFlowInlet { mass_flow_rate: 0.2, direction: None };
        assert!(fails(&q, "mass_flow_rate", "value * radius / width").contains("one number for all of it"));
        assert!(q.check_function("mass_flow_rate", "value * (1 + 0.1 * sin(2 * pi * 5 Hz * t))", &p).is_ok());
    }

    #[test]
    fn a_function_takes_the_place_of_what_gave_the_number() {
        let mut b = inlet(3.0);
        b.wind = Some(Default::default());
        b.set_function("speed", Some(" value * 2 "));
        assert!(b.wind.is_none() && b.functions[0].expression == "value * 2");
        b.set_function("speed", Some("value"));
        assert_eq!(b.functions.len(), 1);
        b.thermal = Some(ThermalBc::Temperature { value: 300.0 });
        b.set_function("thermal.value", Some("value + 10 K * t / 1 s"));
        b.set_kind(BoundaryKind::Outlet { pressure: 0.0 });
        b.drop_lost_functions();
        assert_eq!(b.functions.iter().map(|f| f.field.as_str()).collect::<Vec<_>>(), vec!["thermal.value"], "an outlet has no speed");
        b.set_function("thermal.value", None);
        assert!(b.functions.is_empty());
        // files without functions have none, and what was read is not in the file
        let j = serde_json::to_value(&b).unwrap();
        assert!(j.get("functions").is_none(), "{j}");
        b.set_function("pressure", Some("1000 kg/m3 * 9.81 m/s2 * (2 m - z)"));
        b.read_functions(&Values::of(&[])).unwrap();
        let back: Boundary = serde_json::from_value(serde_json::to_value(&b).unwrap()).unwrap();
        assert!(back == b && back.functions[0].function().is_err());
        assert!((b.functions[0].function().unwrap().at(&Place { at: [0.0, 0.0, 1.0], ..Default::default() }, 0.0) - 9810.0).abs() < 1e-9);
    }

    #[test]
    fn a_scalar_keeps_its_function_when_others_come_and_go() {
        let mut b = inlet(3.0);
        let scalar = |name: &str, value: f64, flux: bool| ScalarCondition { scalar: name.into(), value, flux };
        b.scalars = vec![scalar("Smoke", 0.2, false), scalar("CO2 v1.5", 4.0, false)];
        assert_eq!(b.function_fields(), vec!["speed", "scalars.Smoke.value", "scalars.CO2 v1.5.value"]);
        b.set_function("scalars.1.value", Some("value * min(t / 1 s, 1)"));
        assert_eq!(b.functions[0].field, "scalars.CO2 v1.5.value");
        b.scalars.remove(0);
        assert!(b.function_of("scalars.0.value").is_some() && b.function_of("scalars.CO2 v1.5.value").is_some());
        assert_eq!(b.takes_function("scalars.0.value"), Some((Dim::NONE, 4.0, Over::Surface)));
        b.scalars[0].flux = true;
        assert_eq!(b.takes_function("scalars.0.value").unwrap().0, Dim::VELOCITY, "a release in unit m/s");
        b.scalars.clear();
        b.drop_lost_functions();
        assert!(b.functions.is_empty());
    }

    #[test]
    fn the_examples_hold() {
        let none = Values::of(&[]);
        for (what, e, of) in EXAMPLES {
            let dim = if of == Use::Warmth { Dim::TEMPERATURE } else { Dim::VELOCITY };
            let f = ValueFunction::check(e, &none, dim, 3.0).unwrap_or_else(|m| panic!("{what}: {m}"));
            assert_eq!(f.in_time(), of == Use::Time, "{what}");
            assert!(f.at(&at(0.02), 0.3).is_finite(), "{what}");
        }
        // the profiles carry the mean: over a round opening by rings, over a flat one by strips
        let mean = |e: &str, place: &dyn Fn(f64) -> (Place, f64)| {
            let f = ValueFunction::check(e, &none, Dim::VELOCITY, 3.0).unwrap();
            let n = 20000;
            let (mut sum, mut of) = (0.0, 0.0);
            for i in 0..n {
                let (p, w) = place((i as f64 + 0.5) / n as f64);
                sum += w * f.at(&p, 0.0);
                of += w;
            }
            sum / of
        };
        let round = |s: f64| (at(0.05 * s), s);
        let flat = |s: f64| (Place { edge: 0.05 * s, width: 0.2, ..Default::default() }, 1.0);
        assert!((mean(EXAMPLES[0].1, &round) - 3.0).abs() < 1e-6);
        assert!((mean(EXAMPLES[1].1, &flat) - 3.0).abs() < 1e-6);
        assert!((mean(EXAMPLES[2].1, &round) - 3.0).abs() < 2e-3, "{}", mean(EXAMPLES[2].1, &round));
    }
}
