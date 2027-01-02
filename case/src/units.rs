// SPDX-License-Identifier: AGPL-3.0-or-later
//! Unit-aware input and display. Users type "12 kn", "15°", "0.6 mm", "1.5e-5 m2/s" or
//! "1.005 kJ/(kg·K)"; FluidCraft stores SI and checks the dimension, so a speed field never
//! silently takes a length.
//!
//! Angles have their own dimension here (radians), so "15°" is accepted where an angle is
//! expected and refused where a plain number is. "°C" and "°F" on their own are temperatures
//! (with their offset: "20 °C" is 293.15 K); inside a unit ("J/(kg·°C)") they are a step of one
//! degree. A comma is a decimal mark ("2,5 m"); "1,000" is refused, since it may mean 1000 or 1.

use serde::{Deserialize, Serialize};
use std::fmt;

/// Physical dimension as exponents of length, mass, time, temperature, angle and amount of
/// substance (mol).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, Serialize, Deserialize, Default)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct Dim(pub [i8; 6]);

impl Dim {
    pub const NONE: Dim = Dim([0, 0, 0, 0, 0, 0]);
    pub const LENGTH: Dim = Dim([1, 0, 0, 0, 0, 0]);
    pub const MASS: Dim = Dim([0, 1, 0, 0, 0, 0]);
    pub const TIME: Dim = Dim([0, 0, 1, 0, 0, 0]);
    pub const TEMPERATURE: Dim = Dim([0, 0, 0, 1, 0, 0]);
    pub const ANGLE: Dim = Dim([0, 0, 0, 0, 1, 0]);
    pub const AMOUNT: Dim = Dim([0, 0, 0, 0, 0, 1]);
    pub const AREA: Dim = Dim([2, 0, 0, 0, 0, 0]);
    pub const VOLUME: Dim = Dim([3, 0, 0, 0, 0, 0]);
    pub const VELOCITY: Dim = Dim([1, 0, -1, 0, 0, 0]);
    pub const ACCELERATION: Dim = Dim([1, 0, -2, 0, 0, 0]);
    pub const FORCE: Dim = Dim([1, 1, -2, 0, 0, 0]);
    /// A force per length, N/m: a surface tension.
    pub const FORCE_PER_LENGTH: Dim = Dim([0, 1, -2, 0, 0, 0]);
    /// A moment, or an energy (N·m = J).
    pub const MOMENT: Dim = Dim([2, 1, -2, 0, 0, 0]);
    pub const ENERGY: Dim = Dim::MOMENT;
    pub const POWER: Dim = Dim([2, 1, -3, 0, 0, 0]);
    pub const PRESSURE: Dim = Dim([-1, 1, -2, 0, 0, 0]);
    pub const DENSITY: Dim = Dim([-3, 1, 0, 0, 0, 0]);
    pub const KINEMATIC_VISCOSITY: Dim = Dim([2, 0, -1, 0, 0, 0]);
    pub const DYNAMIC_VISCOSITY: Dim = Dim([-1, 1, -1, 0, 0, 0]);
    pub const FREQUENCY: Dim = Dim([0, 0, -1, 0, 0, 0]);
    pub const ANGULAR_VELOCITY: Dim = Dim([0, 0, -1, 0, 1, 0]);
    pub const INERTIA: Dim = Dim([2, 1, 0, 0, 0, 0]);
    /// W/m²
    pub const HEAT_FLUX: Dim = Dim([0, 1, -3, 0, 0, 0]);
    /// W/m³
    pub const POWER_DENSITY: Dim = Dim([-1, 1, -3, 0, 0, 0]);
    /// J/(kg·K)
    pub const SPECIFIC_HEAT: Dim = Dim([2, 0, -2, -1, 0, 0]);
    /// W/(m·K)
    pub const CONDUCTIVITY: Dim = Dim([1, 1, -3, -1, 0, 0]);
    /// W/(m²·K)
    pub const HEAT_TRANSFER_COEFFICIENT: Dim = Dim([0, 1, -3, -1, 0, 0]);
    /// m²·K/W (a contact resistance)
    pub const THERMAL_RESISTANCE: Dim = Dim([0, -1, 3, 1, 0, 0]);
    /// 1/K
    pub const EXPANSION: Dim = Dim([0, 0, 0, -1, 0, 0]);
    /// kg/mol
    pub const MOLAR_MASS: Dim = Dim([0, 1, 0, 0, 0, -1]);
    /// kg/s
    pub const MASS_FLOW: Dim = Dim([0, 1, -1, 0, 0, 0]);
    /// m³/s
    pub const VOLUME_FLOW: Dim = Dim([3, 0, -1, 0, 0, 0]);
    /// Pa/m
    pub const PRESSURE_GRADIENT: Dim = Dim([-2, 1, -2, 0, 0, 0]);
    /// 1/m
    pub const PER_LENGTH: Dim = Dim([-1, 0, 0, 0, 0, 0]);
    /// m⁴
    pub const SECOND_MOMENT: Dim = Dim([4, 0, 0, 0, 0, 0]);
    /// Joules per kilogram: a fuel's heat of combustion.
    pub const SPECIFIC_ENERGY: Dim = Dim([2, 0, -2, 0, 0, 0]);

    /// `self` times `o` to the power `k`, or None when an exponent grows too large.
    pub fn times(self, o: Dim, k: i32) -> Option<Dim> {
        let mut d = self.0;
        for (a, b) in d.iter_mut().zip(o.0) {
            *a = i8::try_from(*a as i32 + k * b as i32).ok()?;
        }
        Some(Dim(d))
    }

    /// The SI unit for this dimension, e.g. "m/s" or "kg/m³".
    pub fn si_unit(self) -> String {
        const NAMES: [&str; 6] = ["m", "kg", "s", "K", "rad", "mol"];
        let sup = |e: i8| match e.abs() {
            1 => String::new(),
            2 => "²".into(),
            3 => "³".into(),
            4 => "⁴".into(),
            n => format!("^{n}"),
        };
        let num: Vec<String> = (0..6).filter(|&i| self.0[i] > 0).map(|i| format!("{}{}", NAMES[i], sup(self.0[i]))).collect();
        let den: Vec<String> = (0..6).filter(|&i| self.0[i] < 0).map(|i| format!("{}{}", NAMES[i], sup(self.0[i]))).collect();
        match (num.is_empty(), den.is_empty()) {
            (true, true) => String::new(),
            (false, true) => num.join("·"),
            (true, false) => format!("1/{}", den.join("·")),
            (false, false) => format!("{}/{}", num.join("·"), den.join("·")),
        }
    }

    /// Plain name of common dimensions, for error messages.
    pub fn describe(self) -> String {
        let known = [
            (Dim::NONE, "a plain number"),
            (Dim::LENGTH, "a length"),
            (Dim::MASS, "a mass"),
            (Dim::TIME, "a time"),
            (Dim::TEMPERATURE, "a temperature"),
            (Dim::ANGLE, "an angle"),
            (Dim::AMOUNT, "an amount of substance"),
            (Dim::AREA, "an area"),
            (Dim::VOLUME, "a volume"),
            (Dim::VELOCITY, "a speed"),
            (Dim::ACCELERATION, "an acceleration"),
            (Dim::FORCE, "a force"),
            (Dim::FORCE_PER_LENGTH, "a force per length"),
            (Dim::MOMENT, "a moment or an energy"),
            (Dim::POWER, "a power"),
            (Dim::PRESSURE, "a pressure"),
            (Dim::DENSITY, "a density"),
            (Dim::KINEMATIC_VISCOSITY, "a kinematic viscosity"),
            (Dim::DYNAMIC_VISCOSITY, "a dynamic viscosity"),
            (Dim::FREQUENCY, "a frequency"),
            (Dim::ANGULAR_VELOCITY, "an angular speed"),
            (Dim::INERTIA, "a moment of inertia"),
            (Dim::HEAT_FLUX, "a heat flux"),
            (Dim::POWER_DENSITY, "a power per volume"),
            (Dim::SPECIFIC_HEAT, "a specific heat"),
            (Dim::CONDUCTIVITY, "a thermal conductivity"),
            (Dim::HEAT_TRANSFER_COEFFICIENT, "a heat transfer coefficient"),
            (Dim::EXPANSION, "a thermal expansion coefficient"),
            (Dim::MOLAR_MASS, "a molar mass"),
            (Dim::MASS_FLOW, "a mass flow"),
            (Dim::VOLUME_FLOW, "a volume flow"),
            (Dim::PRESSURE_GRADIENT, "a pressure gradient"),
            (Dim::PER_LENGTH, "a value per length"),
            (Dim::SECOND_MOMENT, "a second moment of area"),
            (Dim::SPECIFIC_ENERGY, "an energy per mass"),
        ];
        known.iter().find(|(d, _)| *d == self).map(|(_, n)| n.to_string()).unwrap_or_else(|| format!("a quantity in {}", self.si_unit()))
    }
}

/// A value in SI units with its dimension.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct Quantity {
    pub si: f64,
    pub dim: Dim,
}

/// (name, factor to SI, dimension)
const UNITS: &[(&str, f64, Dim)] = &[
    ("m", 1.0, Dim::LENGTH),
    ("mm", 1e-3, Dim::LENGTH),
    ("µm", 1e-6, Dim::LENGTH),
    ("um", 1e-6, Dim::LENGTH),
    ("cm", 1e-2, Dim::LENGTH),
    ("km", 1e3, Dim::LENGTH),
    ("in", 0.0254, Dim::LENGTH),
    ("ft", 0.3048, Dim::LENGTH),
    ("yd", 0.9144, Dim::LENGTH),
    ("mi", 1609.344, Dim::LENGTH),
    ("nmi", 1852.0, Dim::LENGTH),
    ("s", 1.0, Dim::TIME),
    ("ms", 1e-3, Dim::TIME),
    ("µs", 1e-6, Dim::TIME),
    ("us", 1e-6, Dim::TIME),
    ("min", 60.0, Dim::TIME),
    ("h", 3600.0, Dim::TIME),
    ("kg", 1.0, Dim::MASS),
    ("g", 1e-3, Dim::MASS),
    ("mg", 1e-6, Dim::MASS),
    ("t", 1e3, Dim::MASS),
    ("lb", 0.45359237, Dim::MASS),
    ("lbm", 0.45359237, Dim::MASS),
    ("K", 1.0, Dim::TEMPERATURE),
    // a step of one degree; alone, "20 °C" and "68 °F" are temperatures with their offset
    ("°C", 1.0, Dim::TEMPERATURE),
    ("degC", 1.0, Dim::TEMPERATURE),
    ("°F", 5.0 / 9.0, Dim::TEMPERATURE),
    ("degF", 5.0 / 9.0, Dim::TEMPERATURE),
    ("mol", 1.0, Dim::AMOUNT),
    ("kmol", 1e3, Dim::AMOUNT),
    ("rad", 1.0, Dim::ANGLE),
    ("deg", std::f64::consts::PI / 180.0, Dim::ANGLE),
    ("°", std::f64::consts::PI / 180.0, Dim::ANGLE),
    ("kn", 1852.0 / 3600.0, Dim::VELOCITY),
    ("kt", 1852.0 / 3600.0, Dim::VELOCITY),
    ("mph", 0.44704, Dim::VELOCITY),
    ("N", 1.0, Dim::FORCE),
    ("mN", 1e-3, Dim::FORCE),
    ("kN", 1e3, Dim::FORCE),
    ("MN", 1e6, Dim::FORCE),
    ("lbf", 4.4482216152605, Dim::FORCE),
    ("Pa", 1.0, Dim::PRESSURE),
    ("mPa", 1e-3, Dim::PRESSURE),
    ("hPa", 1e2, Dim::PRESSURE),
    ("kPa", 1e3, Dim::PRESSURE),
    ("MPa", 1e6, Dim::PRESSURE),
    ("GPa", 1e9, Dim::PRESSURE),
    ("bar", 1e5, Dim::PRESSURE),
    ("mbar", 1e2, Dim::PRESSURE),
    ("psi", 6894.757293168361, Dim::PRESSURE),
    ("atm", 101325.0, Dim::PRESSURE),
    ("cP", 1e-3, Dim::DYNAMIC_VISCOSITY),
    ("St", 1e-4, Dim::KINEMATIC_VISCOSITY),
    ("cSt", 1e-6, Dim::KINEMATIC_VISCOSITY),
    ("Hz", 1.0, Dim::FREQUENCY),
    ("kHz", 1e3, Dim::FREQUENCY),
    ("rpm", 2.0 * std::f64::consts::PI / 60.0, Dim::ANGULAR_VELOCITY),
    ("J", 1.0, Dim::ENERGY),
    ("kJ", 1e3, Dim::ENERGY),
    ("MJ", 1e6, Dim::ENERGY),
    ("W", 1.0, Dim::POWER),
    ("kW", 1e3, Dim::POWER),
    ("MW", 1e6, Dim::POWER),
    ("L", 1e-3, Dim::VOLUME),
    // US gallons a minute
    ("gpm", 3.785411784e-3 / 60.0, Dim::VOLUME_FLOW),
    ("gn", 9.80665, Dim::ACCELERATION),
    // a fraction: turbulence intensity "5 %"
    ("%", 0.01, Dim::NONE),
];

/// The names of the units that can be typed, for help.
pub fn unit_names() -> impl Iterator<Item = &'static str> {
    UNITS.iter().map(|(n, ..)| *n)
}

/// The digit a superscript character stands for ('²' is '2'), or '-' for '⁻'.
pub fn superscript(c: char) -> Option<char> {
    Some(match c {
        '⁰' => '0',
        '¹' => '1',
        '²' => '2',
        '³' => '3',
        '⁴' => '4',
        '⁵' => '5',
        '⁶' => '6',
        '⁷' => '7',
        '⁸' => '8',
        '⁹' => '9',
        '⁻' => '-',
        _ => return None,
    })
}

/// A character that can be part of a unit's name: a letter, "°", "µ" or "%".
fn name_char(c: char) -> bool {
    c.is_alphabetic() || matches!(c, '°' | 'µ' | '%')
}

/// One unit name's factor and dimension; the hint names a unit spelt like it.
fn named(name: &str) -> Result<(f64, Dim), String> {
    if let Some((_, f, d)) = UNITS.iter().find(|(n, _, _)| *n == name) {
        return Ok((*f, *d));
    }
    let alike: Vec<&str> = UNITS.iter().map(|(n, ..)| *n).filter(|n| n.eq_ignore_ascii_case(name)).collect();
    Err(if alike.is_empty() { format!("unknown unit \"{name}\"") } else { format!("unknown unit \"{name}\"; did you mean {}?", alike.join(" or ")) })
}

/// Reads a unit such as "J/(kg·K)": names with powers, joined by "·", "*" or a space; after a
/// "/" everything up to the next ")" is below the line ("kg/m·s" is kg/(m·s)).
struct UnitReader<'a> {
    s: Vec<char>,
    i: usize,
    text: &'a str,
}

impl UnitReader<'_> {
    fn ws(&mut self) {
        while self.s.get(self.i).is_some_and(|c| c.is_whitespace()) {
            self.i += 1;
        }
    }

    fn here(&self) -> String {
        self.s[self.i..].iter().collect()
    }

    /// Units multiplied and divided, up to the end or a ")".
    fn product(&mut self, depth: usize) -> Result<(f64, Dim), String> {
        if depth > 8 {
            return Err(format!("too many brackets in \"{}\"", self.text));
        }
        let (mut f, mut d) = (1.0, Dim::NONE);
        // after the first "/", the rest is below the line
        let mut below = false;
        let mut any = false;
        loop {
            self.ws();
            match self.s.get(self.i) {
                None | Some(')') => break,
                Some('/') => {
                    if !any {
                        return Err(format!("\"{}\" starts with \"/\": write 1/s for per second", self.text));
                    }
                    self.i += 1;
                    below = true;
                    self.ws();
                    if matches!(self.s.get(self.i), None | Some(')' | '/' | '*' | '·' | '⋅')) {
                        return Err(format!("nothing after \"/\" in \"{}\"", self.text));
                    }
                    continue;
                }
                Some('*' | '·' | '⋅') => {
                    if !any {
                        return Err(format!("\"{}\" starts with \"{}\"", self.text, self.s[self.i]));
                    }
                    self.i += 1;
                    continue;
                }
                _ => {}
            }
            let (ff, dd) = self.factor(depth)?;
            let k = if below { -1 } else { 1 };
            f *= ff.powi(k);
            d = d.times(dd, k).ok_or_else(|| format!("the powers in \"{}\" are too high", self.text))?;
            any = true;
        }
        Ok((f, d))
    }

    /// "1", a unit name or a bracketed unit, with its power.
    fn factor(&mut self, depth: usize) -> Result<(f64, Dim), String> {
        let (f, d) = match self.s.get(self.i) {
            Some('(') => {
                self.i += 1;
                let inner = self.product(depth + 1)?;
                if self.s.get(self.i) != Some(&')') {
                    return Err(format!("a \"(\" without its \")\" in \"{}\"", self.text));
                }
                self.i += 1;
                inner
            }
            Some('1') if !self.s.get(self.i + 1).is_some_and(|c| c.is_ascii_digit()) => {
                self.i += 1;
                (1.0, Dim::NONE)
            }
            Some(&c) if name_char(c) => {
                let a = self.i;
                // "%" stands alone; a name is letters (with ° and µ)
                if c == '%' {
                    self.i += 1;
                } else {
                    while self.s.get(self.i).is_some_and(|&c| name_char(c) && c != '%') {
                        self.i += 1;
                    }
                }
                let name: String = self.s[a..self.i].iter().collect();
                named(&name)?
            }
            _ => return Err(format!("unexpected \"{}\" in unit \"{}\"", self.here(), self.text)),
        };
        let p = self.power()?;
        let d = Dim::NONE.times(d, p).ok_or_else(|| format!("the powers in \"{}\" are too high", self.text))?;
        Ok((f.powi(p), d))
    }

    /// A power after a unit: "^2", "^-1", "²", "⁻¹", or digits right after its name ("m2",
    /// "s-1"); 1 without one.
    fn power(&mut self) -> Result<i32, String> {
        let s = &self.s;
        let mut digits = String::new();
        let mut j = self.i;
        if s.get(j) == Some(&'^') {
            j += 1;
            let paren = s.get(j) == Some(&'(');
            if paren {
                j += 1;
            }
            if matches!(s.get(j), Some('-' | '+')) {
                digits.push(s[j]);
                j += 1;
            }
            while s.get(j).is_some_and(|c| c.is_ascii_digit()) {
                digits.push(s[j]);
                j += 1;
            }
            if paren {
                if s.get(j) != Some(&')') {
                    return Err(format!("a power in \"{}\" is not closed with \")\"", self.text));
                }
                j += 1;
            }
            if !digits.chars().any(|c| c.is_ascii_digit()) {
                return Err(format!("\"^\" needs a whole number after it in \"{}\"", self.text));
            }
        } else if s.get(j).and_then(|c| superscript(*c)).is_some() {
            while let Some(c) = s.get(j).and_then(|c| superscript(*c)) {
                digits.push(c);
                j += 1;
            }
        } else if s.get(j).is_some_and(|c| c.is_ascii_digit()) || (s.get(j) == Some(&'-') && s.get(j + 1).is_some_and(|c| c.is_ascii_digit())) {
            digits.push(s[j]);
            j += 1;
            while s.get(j).is_some_and(|c| c.is_ascii_digit()) {
                digits.push(s[j]);
                j += 1;
            }
        } else {
            return Ok(1);
        }
        self.i = j;
        digits.parse::<i32>().ok().filter(|p| p.abs() <= 12).ok_or_else(|| format!("bad power \"{digits}\" in \"{}\"", self.text))
    }
}

/// Parse a unit expression such as "m/s", "kg/m3", "m2/s", "N·m", "km/h", "J/(kg·K)" or
/// "W/(m²·K)". "°C" and "°F" in it are steps of one degree ([`to_si`] gives the offset of a
/// temperature in them).
pub fn parse_unit(text: &str) -> Result<(f64, Dim), String> {
    let t = text.trim();
    if t.is_empty() {
        return Ok((1.0, Dim::NONE));
    }
    let mut r = UnitReader { s: t.chars().collect(), i: 0, text: t };
    let v = r.product(0)?;
    if r.i < r.s.len() {
        return Err(format!("a \")\" without its \"(\" in \"{t}\""));
    }
    Ok(v)
}

/// A temperature unit with an offset: its factor to kelvin and its zero in kelvin, for
/// "°C" and "°F" on their own.
fn absolute(unit: &str) -> Option<(f64, f64)> {
    match unit.trim() {
        "°C" | "degC" => Some((1.0, 273.15)),
        "°F" | "degF" => Some((5.0 / 9.0, 459.67 * 5.0 / 9.0)),
        _ => None,
    }
}

/// Where the zero of `unit` is, in SI units: 273.15 K for °C, 0 for any but a temperature's.
pub fn zero_of(unit: &str) -> f64 {
    absolute(unit).map_or(0.0, |(_, zero)| zero)
}

/// `v` given in `unit` as an SI value: "°C" and "°F" on their own are temperatures with their
/// offset (20 °C is 293.15 K).
pub fn to_si(v: f64, unit: &str) -> Result<f64, String> {
    match absolute(unit) {
        Some((f, zero)) => Ok(v * f + zero),
        None => Ok(v * parse_unit(unit)?.0),
    }
}

/// An SI value given in `unit` ([`to_si`] backwards).
pub fn from_si(si: f64, unit: &str) -> Result<f64, String> {
    match absolute(unit) {
        Some((f, zero)) => Ok((si - zero) / f),
        None => Ok(si / parse_unit(unit)?.0),
    }
}

/// How values are shown: those of a report, or the numbers along a colour bar. They are held in a unit of
/// their own, which is the SI one for most and % or g/m³ for some fields.
#[derive(Clone, Debug, PartialEq)]
pub struct ShownAs {
    pub unit: String,
    /// How many of their own unit one `unit` is (1000 for kN of N), and where its zero is (273.15 K for °C).
    size: f64,
    zero: f64,
}

impl ShownAs {
    /// Values as they are, in their own `unit`.
    pub fn own(unit: &str) -> ShownAs {
        ShownAs { unit: unit.to_string(), size: 1.0, zero: 0.0 }
    }

    /// Whether the unit's zero is another than their own unit's: twice as many °C is not twice as hot.
    pub fn is_shifted(&self) -> bool {
        self.zero != 0.0
    }

    /// A value in its own unit as it is shown.
    pub fn of(&self, own: f64) -> f64 {
        (own - self.zero) / self.size
    }

    /// In its own unit, a value that is shown.
    pub fn si(&self, shown: f64) -> f64 {
        shown * self.size + self.zero
    }
}

/// Values held in `own` as shown in `unit`, or why that cannot show them ([`display_factor`]).
/// A `temperature` ([`crate::scene::FieldRef::is_temperature`]) in °C or °F counts from the zero of that
/// unit; a difference of two does not, so what may be one stays in kelvin.
pub fn in_unit(own: &str, temperature: bool, unit: &str) -> Result<ShownAs, String> {
    let size = display_factor(own, unit)?;
    let shown = |size, zero| Ok(ShownAs { unit: unit.to_string(), size, zero });
    match (zero_of(unit), zero_of(own)) {
        (0.0, 0.0) => shown(size, 0.0),
        // (a field function of yours that says it is in °C is)
        _ if own == unit => shown(1.0, 0.0),
        (zero, _) if temperature => shown(size, zero),
        _ => {
            let two = if zero_of(unit) == 0.0 { own } else { unit };
            Err(format!("\"{two}\" has one number for a temperature and another for a difference of temperatures, and which of the two its values are cannot be told"))
        }
    }
}

/// How many of the unit `own` that values are held in ("N") one `unit` is ("kN": 1000), or why it does
/// not fit: a unit this module does not know, or one of another kind ("m/s" for a force). Not all are
/// held in an SI unit: 12 in a field in % are 12 %, not 1200.
pub fn display_factor(own: &str, unit: &str) -> Result<f64, String> {
    let (held, want) = parse_unit(own)?;
    let (f, dim) = parse_unit(unit)?;
    if dim != want {
        let own = if own.is_empty() { String::new() } else { format!(", in {own}") };
        return Err(format!("\"{unit}\" is {}, but its values are {}{own}", dim.describe(), want.describe()));
    }
    let f = f / held;
    if !(f.is_finite() && f > 0.0) {
        return Err(format!("\"{unit}\" cannot show values"));
    }
    Ok(f)
}

/// Units to show values whose SI unit is `si_unit` in, for a picker; the SI unit first.
pub fn display_units(si_unit: &str) -> Vec<&'static str> {
    const UNITS: [&str; 26] = [
        "N", "kN", "MN", "N m", "kN m", "MN m", "Pa", "kPa", "MPa", "bar", "m/s", "km/h", "kn", "mph", "m²", "cm²", "mm²", "kg/s", "kg/h", "m³/s", "m³/h", "L/s", "L/min", "K",
        "°C", "°F",
    ];
    let Ok((_, want)) = parse_unit(si_unit) else { return vec![] };
    UNITS.into_iter().filter(|u| parse_unit(u).is_ok_and(|(f, d)| d == want && f > 0.0)).collect()
}

/// A number as typed: a point or a comma as the decimal mark ("2.5", "2,5"), with an exponent
/// ("1e-3"). "1,000" is refused, since it may mean 1000 or 1 (a comma followed by three digits
/// is how many write thousands), and so is a number with both marks ("1,000.5").
pub fn read_number(text: &str) -> Result<f64, String> {
    let t = text.trim();
    let bad = || format!("\"{t}\" is not a number");
    if let Some((a, b)) = t.split_once(',') {
        if b.contains(',') || a.contains('.') || b.contains('.') {
            // thousands separators: "1,000,000", "1,000.5"
            let plain: String = t.chars().filter(|c| *c != ',').collect();
            let e = if a.contains('.') { String::new() } else { format!(", e.g. {plain}") };
            return Err(format!("\"{t}\": type the number without a thousands separator{e}"));
        }
        let int = a.trim_start_matches(['-', '+']);
        let frac: String = b.chars().take_while(|c| c.is_ascii_digit()).collect();
        let thousands = !int.is_empty() && int.len() <= 3 && !int.starts_with('0') && int.chars().all(|c| c.is_ascii_digit());
        if thousands && frac.len() == 3 && b.len() == 3 {
            let short = frac.trim_end_matches('0');
            return Err(if short.len() < 3 {
                let value = if short.is_empty() { a.to_string() } else { format!("{a}.{short}") };
                format!("\"{t}\" is ambiguous: type {a}{frac}, or {a},{} for {value} (a comma is a decimal mark here)", if short.is_empty() { "0" } else { short })
            } else {
                format!("\"{t}\" is ambiguous: type {a}{frac}, or {a}.{frac} for the decimal number (a comma is a decimal mark here)")
            });
        }
        return t.replace(',', ".").parse::<f64>().map_err(|_| bad());
    }
    t.parse::<f64>().map_err(|_| bad())
}

impl Quantity {
    /// Parse "12 kn", "15°", "20 °C", "68 °F", "3e-5" (a plain number), "0.6mm" or
    /// "1.005 kJ/(kg·K)".
    pub fn parse(text: &str) -> Result<Quantity, String> {
        let t = text.trim();
        let split = t.char_indices().find(|&(i, c)| {
            !(c.is_ascii_digit()
                || c == '.'
                || c == ','
                || c == '+'
                || (c == '-' && (i == 0 || t[..i].ends_with(['e', 'E'])))
                || ((c == 'e' || c == 'E') && i > 0 && t[i + 1..].starts_with(|n: char| n.is_ascii_digit() || n == '-' || n == '+')))
        });
        let (num, unit) = match split {
            Some((i, _)) => t.split_at(i),
            None => (t, ""),
        };
        if num.trim().is_empty() {
            return Err(format!("\"{t}\" does not start with a number"));
        }
        let v = read_number(num).map_err(|e| if num.contains(',') { e } else { format!("\"{t}\" does not start with a number") })?;
        let unit = unit.trim();
        if let Some((f, zero)) = absolute(unit) {
            return Ok(Quantity { si: v * f + zero, dim: Dim::TEMPERATURE });
        }
        let (f, dim) = parse_unit(unit)?;
        Ok(Quantity { si: v * f, dim })
    }

    /// Parse and require `dim`. A bare number is taken to be in SI units.
    pub fn parse_as(text: &str, dim: Dim) -> Result<f64, String> {
        let q = Quantity::parse(text)?;
        if q.dim == dim || (q.dim == Dim::NONE && !text.trim().ends_with(|c: char| c.is_alphabetic() || c == '°' || c == '%')) {
            Ok(q.si)
        } else {
            Err(mismatch(q.dim, dim, &dim.si_unit()))
        }
    }

    /// Show an SI value in `unit` (e.g. "kn"), with 4 significant digits.
    pub fn format(si: f64, unit: &str) -> Result<String, String> {
        let v = from_si(si, unit)?;
        let sep = if unit == "°" { "" } else { " " };
        Ok(format!("{}{sep}{unit}", sig(v)).trim_end().to_string())
    }
}

/// What to say when a value of dimension `got` was typed where `want` is expected, shown in
/// `unit`: "a length was typed, a speed is expected (in m/s)".
pub fn mismatch(got: Dim, want: Dim, unit: &str) -> String {
    let unit = unit.trim();
    let r#in = if unit.is_empty() || want == Dim::NONE { String::new() } else { format!(" (in {unit})") };
    format!("{} was typed, {} is expected{in}", got.describe(), want.describe())
}

fn sig(v: f64) -> String {
    if v == 0.0 || !v.is_finite() {
        return format!("{v}");
    }
    let mag = v.abs().log10().floor() as i32;
    if !(-3..6).contains(&mag) {
        return format!("{v:.3e}");
    }
    let dec = (3 - mag).max(0) as usize;
    let s = format!("{v:.dec$}");
    if s.contains('.') {
        s.trim_end_matches('0').trim_end_matches('.').to_string()
    } else {
        s
    }
}

impl fmt::Display for Quantity {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let u = self.dim.si_unit();
        if u.is_empty() {
            write!(f, "{}", sig(self.si))
        } else {
            write!(f, "{} {u}", sig(self.si))
        }
    }
}

// ---------------------------------------------------------------- preferred units

use std::cell::RefCell;
use std::collections::BTreeMap;
use std::sync::atomic::{AtomicU64, Ordering};
use std::sync::RwLock;

/// A kind of quantity a person picks a unit for: "speed" is shown in m/s, km/h, kn, mph or ft/s.
pub struct Kind {
    /// The name `units.set` takes: "length", "speed", "temperature", ….
    pub name: &'static str,
    /// For "Show speeds in".
    pub plural: &'static str,
    pub dim: Dim,
    /// The SI unit, the one stored.
    pub si: &'static str,
    /// The units to choose from, the SI one first.
    pub choices: &'static [&'static str],
}

/// Every kind of quantity with a preferred unit.
pub const KINDS: &[Kind] = &[
    Kind { name: "length", plural: "lengths", dim: Dim::LENGTH, si: "m", choices: &["m", "mm", "cm", "km", "in", "ft", "mi", "nmi"] },
    Kind { name: "speed", plural: "speeds", dim: Dim::VELOCITY, si: "m/s", choices: &["m/s", "km/h", "kn", "mph", "ft/s"] },
    Kind { name: "area", plural: "areas", dim: Dim::AREA, si: "m²", choices: &["m²", "cm²", "mm²", "in²", "ft²"] },
    Kind { name: "mass", plural: "masses", dim: Dim::MASS, si: "kg", choices: &["kg", "g", "t", "lb"] },
    Kind { name: "temperature", plural: "temperatures", dim: Dim::TEMPERATURE, si: "K", choices: &["K", "°C", "°F"] },
    Kind { name: "force", plural: "forces", dim: Dim::FORCE, si: "N", choices: &["N", "kN", "MN", "lbf"] },
    Kind { name: "pressure", plural: "pressures", dim: Dim::PRESSURE, si: "Pa", choices: &["Pa", "kPa", "MPa", "bar", "psi", "atm"] },
    Kind { name: "volume flow", plural: "volume flows", dim: Dim::VOLUME_FLOW, si: "m³/s", choices: &["m³/s", "m³/h", "L/s", "L/min", "ft³/min", "gpm"] },
    Kind { name: "mass flow", plural: "mass flows", dim: Dim::MASS_FLOW, si: "kg/s", choices: &["kg/s", "g/s", "kg/h", "t/h", "lb/s"] },
    Kind { name: "angle", plural: "angles", dim: Dim::ANGLE, si: "rad", choices: &["rad", "°"] },
];

/// The kind of quantity with this name ("speed"), also in the plural or with other case.
pub fn kind_named(name: &str) -> Option<&'static Kind> {
    let n = name.trim().to_lowercase();
    KINDS.iter().find(|k| k.name == n || k.plural == n)
}

/// The kind of quantity of dimension `d`.
pub fn kind_of_dim(d: Dim) -> Option<&'static Kind> {
    KINDS.iter().find(|k| k.dim == d)
}

impl Kind {
    /// The choice that `unit` spells ("degC", "deg", "KM/H" and "m2" as well as the choice itself).
    pub fn choice(&self, unit: &str) -> Option<&'static str> {
        let u = unit.trim();
        let alias = match u {
            "degC" | "C" | "celsius" => "°C",
            "degF" | "F" | "fahrenheit" => "°F",
            "deg" | "degree" | "degrees" => "°",
            "m2" => "m²",
            "cm2" => "cm²",
            "mm2" => "mm²",
            "in2" => "in²",
            "ft2" => "ft²",
            "m3/s" => "m³/s",
            "m3/h" => "m³/h",
            "ft3/min" | "cfm" => "ft³/min",
            other => other,
        };
        self.choices.iter().copied().find(|c| *c == alias).or_else(|| self.choices.iter().copied().find(|c| c.eq_ignore_ascii_case(alias)))
    }

    /// "1 m/s = 3.6 km/h", for a table; a temperature gives "300 K = 26.85 °C".
    pub fn example(&self, unit: &str) -> String {
        let one = if self.dim == Dim::TEMPERATURE { 300.0 } else { 1.0 };
        let shown = Quantity::format(one, unit).unwrap_or_default();
        format!("{} = {shown}", Quantity::format(one, self.si).unwrap_or_default())
    }
}

/// Names of the presets, in the order a menu lists them.
pub const PRESETS: [&str; 3] = ["SI", "SI (mm, km/h, °C, kN)", "US (ft, kn, °F, lbf, psi)"];

/// The unit each kind of quantity is shown in, for a person (a user's choice kept with their
/// Studio settings, or a case's own, saved in it). A kind without an entry is shown as each
/// field and report has it (SI). Stored values, the journal and the commands stay SI: this only
/// changes what is shown and what a bare number typed means.
#[derive(Clone, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct Preferred {
    /// Kind of quantity ("speed") to unit ("km/h").
    #[serde(default)]
    pub by_quantity: BTreeMap<String, String>,
}

impl Preferred {
    /// The preset called `name` (exact, or the first word: "us", "si").
    pub fn preset(name: &str) -> Option<Preferred> {
        let n = name.trim();
        let pick = PRESETS.iter().position(|p| p.eq_ignore_ascii_case(n)).or_else(|| PRESETS.iter().position(|p| p.split(' ').next().is_some_and(|w| w.eq_ignore_ascii_case(n)) && n.len() >= 2 && !n.contains(' ')))?;
        let pairs: &[(&str, &str)] = match pick {
            0 => &[],
            1 => &[("length", "mm"), ("speed", "km/h"), ("temperature", "°C"), ("force", "kN")],
            _ => &[("length", "ft"), ("speed", "kn"), ("temperature", "°F"), ("force", "lbf"), ("pressure", "psi"), ("area", "ft²"), ("mass", "lb")],
        };
        Some(Preferred { by_quantity: pairs.iter().map(|(k, u)| (k.to_string(), u.to_string())).collect() })
    }

    /// The name of the preset these are, or "Custom".
    pub fn preset_name(&self) -> &'static str {
        PRESETS.iter().copied().find(|p| Preferred::preset(p).as_ref() == Some(self)).unwrap_or("Custom")
    }

    /// Show `quantity` in `unit`; "default" (or an empty text) takes the entry away, so each
    /// field and report is shown as it is. Err: the quantity or unit is unknown, with the ones
    /// there are.
    pub fn set(&mut self, quantity: &str, unit: &str) -> Result<(), String> {
        let k = kind_named(quantity).ok_or_else(|| format!("unknown quantity \"{}\"; the quantities are {}", quantity.trim(), KINDS.iter().map(|k| k.name).collect::<Vec<_>>().join(", ")))?;
        if unit.trim().is_empty() || unit.trim().eq_ignore_ascii_case("default") {
            self.by_quantity.remove(k.name);
            return Ok(());
        }
        let u = k.choice(unit).ok_or_else(|| format!("{} cannot be shown in \"{}\"; the units are {}", k.plural, unit.trim(), k.choices.join(", ")))?;
        self.by_quantity.insert(k.name.to_string(), u.to_string());
        Ok(())
    }

    /// The unit chosen for values of dimension `d`, if one is.
    pub fn unit_for(&self, d: Dim) -> Option<&'static str> {
        let k = kind_of_dim(d)?;
        let u = self.by_quantity.get(k.name)?;
        k.choices.iter().copied().find(|c| c == u)
    }

    /// `declared` (the unit a field or report has by itself) or, when a unit is chosen for its
    /// kind, that one.
    pub fn shown_in<'a>(&self, declared: &'a str) -> &'a str {
        match parse_unit(declared) {
            Ok((_, d)) if d != Dim::NONE => self.unit_for(d).unwrap_or(declared),
            _ => declared,
        }
    }
}

static USER: RwLock<Preferred> = RwLock::new(Preferred { by_quantity: BTreeMap::new() });
static CASE: RwLock<Option<Preferred>> = RwLock::new(None);
static CHANGES: AtomicU64 = AtomicU64::new(0);

/// How many times the preferred units have changed since the program started: what was worked out
/// to be shown before the last of them is in the units of then.
pub fn changes() -> u64 {
    CHANGES.load(Ordering::Relaxed)
}

fn read<T>(l: &RwLock<T>) -> std::sync::RwLockReadGuard<'_, T> {
    l.read().unwrap_or_else(|e| e.into_inner())
}

fn write<T>(l: &RwLock<T>) -> std::sync::RwLockWriteGuard<'_, T> {
    l.write().unwrap_or_else(|e| e.into_inner())
}

/// The person's own preferred units (the process has one person).
pub fn user() -> Preferred {
    read(&USER).clone()
}

/// Set the person's own preferred units.
pub fn set_user(p: Preferred) {
    let mut now = write(&USER);
    if *now != p {
        *now = p;
        CHANGES.fetch_add(1, Ordering::Relaxed);
    }
}

/// The open case's own preferred units, if it has them.
pub fn case_override() -> Option<Preferred> {
    read(&CASE).clone()
}

/// Tell this module which case's own units are in force (None: the person's).
pub fn set_case_override(p: Option<Preferred>) {
    let now = read(&CASE);
    if *now != p {
        drop(now);
        *write(&CASE) = p;
        CHANGES.fetch_add(1, Ordering::Relaxed);
    }
}

thread_local! {
    /// The units in force on this thread alone ([`preferring`]).
    static HERE: RefCell<Option<Preferred>> = const { RefCell::new(None) };
}

/// Run `f` with `p` as the units in force on this thread, whatever the person and the case chose:
/// for the tests, which run side by side in one program.
#[doc(hidden)]
pub fn preferring<R>(p: Preferred, f: impl FnOnce() -> R) -> R {
    struct Back(Option<Preferred>);
    impl Drop for Back {
        fn drop(&mut self) {
            HERE.set(self.0.take());
        }
    }
    let _back = Back(HERE.replace(Some(p)));
    f()
}

/// What `with` finds in the units in force: the open case's own when it has them, else the
/// person's.
fn in_force<R>(with: impl Fn(&Preferred) -> R) -> R {
    if let Some(r) = HERE.with_borrow(|h| h.as_ref().map(&with)) {
        return r;
    }
    match &*read(&CASE) {
        Some(p) => with(p),
        None => with(&read(&USER)),
    }
}

/// The units in force: the open case's own when it has them, else the person's.
pub fn active() -> Preferred {
    in_force(Preferred::clone)
}

/// The unit in force for values of dimension `d`, if the person or the case chose one.
pub fn preferred_for(d: Dim) -> Option<&'static str> {
    in_force(|p| p.unit_for(d))
}

/// `declared` as shown with the units in force.
pub fn shown_in(declared: &str) -> &str {
    in_force(|p| p.shown_in(declared))
}

/// A number in `unit` as it is shown: in the unit preferred for its kind, else as it is. One in
/// kelvin is a temperature here, not a difference of two.
pub fn shown(v: f64, unit: &str) -> (f64, &str) {
    let to = shown_in(unit);
    match to_si(v, unit).and_then(|si| from_si(si, to)) {
        Ok(x) if to != unit => (x, to),
        _ => (v, unit),
    }
}

/// A number with its unit in a text people read, in the unit preferred for its kind. The digits
/// asked for are those in its own unit: `format!("{:.2}", In(1.5, "m"))` is "1.50 m", and
/// "4.92 ft" for who prefers feet. A temperature keeps its digits.
#[derive(Clone, Copy, Debug)]
pub struct In<'a>(pub f64, pub &'a str);

impl fmt::Display for In<'_> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let (v, unit) = shown(self.0, self.1);
        let text = match f.precision() {
            _ if unit != self.1 && absolute(unit).is_none() => three(v),
            Some(p) => plain_zero(format!("{v:.p$}")),
            None if unit != self.1 => sig(v),
            None => format!("{v}"),
        };
        write!(f, "{text} {unit}")
    }
}

/// `{:.3e}`, for numbers that may be very small or large.
impl fmt::LowerExp for In<'_> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let (v, unit) = shown(self.0, self.1);
        match f.precision() {
            _ if unit != self.1 => write!(f, "{} {unit}", three(v)),
            Some(p) => write!(f, "{v:.p$e} {unit}"),
            None => write!(f, "{v:e} {unit}"),
        }
    }
}

/// [`In`] for a number that `digits` writes: `written(x, "Pa", short)`.
pub fn written(v: f64, unit: &str, digits: impl Fn(f64) -> String) -> String {
    let (x, u) = shown(v, unit);
    format!("{} {u}", if u == unit || absolute(u).is_some() { plain_zero(digits(x)) } else { three(x) })
}

/// Two numbers with the unit they share: `range(1.0, "to", 2.0, "m", short)` is "1 to 2 m".
pub fn range(a: f64, word: &str, b: f64, unit: &str, digits: impl Fn(f64) -> String) -> String {
    let (x, u) = shown(a, unit);
    let first = if u == unit || absolute(u).is_some() { plain_zero(digits(x)) } else { three(x) };
    format!("{first} {word} {}", written(b, unit, digits))
}

/// A point in space, or three numbers of one unit: "(1, 2, 3) m".
pub fn point(p: [f64; 3], unit: &str, digits: impl Fn(f64) -> String) -> String {
    let u = shown_in(unit);
    let each = p.map(|v| if u == unit { digits(v) } else { three(shown(v, unit).0) });
    format!("({}) {u}", each.join(", "))
}

/// A force in N, kN or MN, as its size asks for, or in the unit preferred for forces.
pub fn force(n: f64) -> String {
    match n.abs() {
        _ if shown_in("N") != "N" => written(n, "N", three),
        a if a >= 1e6 => format!("{:.3} MN", n / 1e6),
        a if a >= 1e3 => format!("{:.2} kN", n / 1e3),
        _ => format!("{n:.1} N"),
    }
}

/// "0" for "-0", which a temperature just below the zero of its unit is written as.
fn plain_zero(text: String) -> String {
    match text.strip_prefix('-') {
        Some(t) if t.chars().all(|c| matches!(c, '0' | '.')) => t.to_string(),
        _ => text,
    }
}

/// A number that came from another unit, to three digits.
fn three(v: f64) -> String {
    if v == 0.0 || !v.is_finite() {
        return format!("{v}");
    }
    let mag = v.abs().log10().floor() as i32;
    if !(-3..6).contains(&mag) {
        return format!("{v:.2e}");
    }
    let s = format!("{v:.*}", (2 - mag).max(0) as usize);
    if s.contains('.') {
        s.trim_end_matches('0').trim_end_matches('.').to_string()
    } else {
        s
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn close(a: f64, b: f64) -> bool {
        (a - b).abs() <= 1e-9 * b.abs().max(1.0)
    }

    #[test]
    fn a_number_in_a_text_has_the_unit_people_prefer() {
        let one = |x: In| format!("{x:.2}|{x:.0}|{x}");
        assert_eq!(one(In(1.5, "m")), "1.50 m|2 m|1.5 m");
        assert_eq!(format!("{:.2e} {:e}", In(1.5e-5, "m"), In(2e4, "Pa")), "1.50e-5 m 2e4 Pa");
        assert_eq!(written(1.5e5, "Pa", |x| format!("{x:.1e}")), "1.5e5 Pa");
        assert_eq!(range(0.14, "to", 0.25, "m", |x| format!("{x:.3}")), "0.140 to 0.250 m");
        assert_eq!([12.0, 3400.0, 5.6e6].map(force), ["12.0 N", "3.40 kN", "5.600 MN"]);
        assert_eq!(point([1.0, 0.0, -0.5], "m", |x| format!("{x:.1}")), "(1.0, 0.0, -0.5) m");
        let us = Preferred::preset("US").unwrap();
        preferring(us, || {
            assert_eq!(one(In(1.5, "m")), "4.92 ft|4.92 ft|4.92 ft");
            assert_eq!(format!("{:.1} and {:.1}", In(20.0, "mm"), In(0.0, "m")), "0.0656 ft and 0 ft");
            assert_eq!(format!("{:.2e} {:e}", In(1.5e-5, "m"), In(2e4, "Pa")), "4.92e-5 ft 2.9 psi");
            assert_eq!(written(1.5e5, "Pa", |x| format!("{x:.1e}")), "21.8 psi");
            assert_eq!(range(0.14, "to", 0.25, "m", |x| format!("{x:.3}")), "0.459 to 0.82 ft");
            assert_eq!([12.0, 3400.0, 5.6e6].map(force), ["2.7 lbf", "764 lbf", "1.26e6 lbf"]);
            assert_eq!(point([1.0, 0.0, -0.5], "m", |x| format!("{x:.1}")), "(3.28, 0, -1.64) ft");
            // of a kind without a unit of its own, and of none at all
            assert_eq!(format!("{:.1} {:.1}", In(3.0, "s"), In(2.0, "W/m²")), "3.0 s 2.0 W/m²");
        });
        let mut c = Preferred::default();
        c.set("temperature", "°C").unwrap();
        preferring(c, || {
            // a temperature keeps its digits, and is no "-0"
            assert_eq!(one(In(300.0, "K")), "26.85 °C|27 °C|26.85 °C");
            assert_eq!(one(In(373.15, "K")), "100.00 °C|100 °C|100 °C");
            assert_eq!(format!("{:.0}", In(273.0, "K")), "0 °C");
            assert_eq!(written(273.0, "K", |x| format!("{x:.0}")), "0 °C");
            assert_eq!(range(273.0, "and", 300.0, "K", |x| format!("{x:.0}")), "0 and 27 °C");
        });
    }

    #[test]
    fn parse() {
        assert!(close(Quantity::parse_as("12 kn", Dim::VELOCITY).unwrap(), 6.17333333333));
        assert!(close(Quantity::parse_as("15°", Dim::ANGLE).unwrap(), 15f64.to_radians()));
        assert!(close(Quantity::parse_as("0.6mm", Dim::LENGTH).unwrap(), 6e-4));
        assert!(close(Quantity::parse_as("1.5e-5 m2/s", Dim::KINEMATIC_VISCOSITY).unwrap(), 1.5e-5));
        assert!(close(Quantity::parse_as("1025 kg/m3", Dim::DENSITY).unwrap(), 1025.0));
        assert!(close(Quantity::parse_as("36 km/h", Dim::VELOCITY).unwrap(), 10.0));
        assert!(close(Quantity::parse_as("3e-5", Dim::TIME).unwrap(), 3e-5), "bare numbers are SI");
        assert!(close(Quantity::parse_as("-2,5 m", Dim::LENGTH).unwrap(), -2.5), "decimal comma");
        assert!(close(Quantity::parse_as("20 °C", Dim::TEMPERATURE).unwrap(), 293.15));
        assert!(close(Quantity::parse_as("2 kN·m", Dim::MOMENT).unwrap(), 2000.0));
        assert!(close(Quantity::parse_as("1 bar", Dim::PRESSURE).unwrap(), 1e5));
        // a fire's heat release rate and a fuel's heat of combustion
        assert!(close(Quantity::parse_as("1.5 MW", Dim::POWER).unwrap(), 1.5e6));
        assert!(close(Quantity::parse_as("250 kW", Dim::POWER).unwrap(), 2.5e5));
        assert!(close(Quantity::parse_as("20 MJ/kg", Dim::SPECIFIC_ENERGY).unwrap(), 2e7));
        assert!(close(Quantity::parse_as("0.0469 kW/s²", Dim::POWER.times(Dim::TIME, -2).unwrap()).unwrap(), 46.9));
        assert!(close(Quantity::parse_as("72.8 mN/m", Dim::FORCE_PER_LENGTH).unwrap(), 0.0728));
        let e = Quantity::parse_as("3 m", Dim::VELOCITY).unwrap_err();
        assert!(e.contains("a length was typed") && e.contains("a speed is expected"), "{e}");
        assert!(Quantity::parse_as("15°", Dim::NONE).is_err());
        assert!(close(Quantity::parse_as("5 %", Dim::NONE).unwrap(), 0.05));
        assert!(close(Quantity::parse_as("0.5%", Dim::NONE).unwrap(), 0.005));
        assert!(Quantity::parse("fast").is_err());
        assert!(Quantity::parse("3 furlongs").is_err());
    }

    /// A field that is not held in an SI unit is shown as it is in its own unit, and the right size in another.
    #[test]
    fn values_held_in_another_unit_than_the_si_one_are_shown_as_they_are() {
        for (own, unit, held, shown) in [
            ("%", "%", 12.0, 12.0),
            ("%", "", 12.0, 0.12),
            ("", "%", 0.12, 12.0),
            ("g/m³", "g/m³", 1.86, 1.86),
            ("g/m³", "kg/m³", 2.0, 0.002),
            ("mg/m³", "g/m³", 1500.0, 1.5),
            ("°", "°", 45.0, 45.0),
            ("°", "rad", 180.0, std::f64::consts::PI),
            ("N", "kN", 1500.0, 1.5),
        ] {
            let s = in_unit(own, false, unit).unwrap();
            assert!(close(s.of(held), shown) && close(s.si(shown), held), "{held} {own}: {} {unit}", s.of(held));
        }
        assert_eq!(in_unit("%", false, "%"), Ok(ShownAs::own("%")));
        // (of the two units it is the one in degrees that cannot be told)
        for (own, unit) in [("K", "°C"), ("°C", "K")] {
            assert!(in_unit(own, false, unit).unwrap_err().starts_with("\"°C\" has one number for a temperature"), "{own} in {unit}");
        }
    }

    /// Every unit Studio shows can be typed back.
    #[test]
    fn units_studio_shows_can_be_typed() {
        let cases: [(&str, f64, Dim); 22] = [
            ("1.005 kJ/(kg·K)", 1005.0, Dim::SPECIFIC_HEAT),
            ("1005 J/(kg·K)", 1005.0, Dim::SPECIFIC_HEAT),
            ("1005 J/(kg*K)", 1005.0, Dim::SPECIFIC_HEAT),
            ("0.026 W/(m·K)", 0.026, Dim::CONDUCTIVITY),
            ("10 W/(m²·K)", 10.0, Dim::HEAT_TRANSFER_COEFFICIENT),
            ("500 W/m²", 500.0, Dim::HEAT_FLUX),
            ("2 kW/m^2", 2000.0, Dim::HEAT_FLUX),
            ("28.97 g/mol", 0.02897, Dim::MOLAR_MASS),
            ("0.029 kg/mol", 0.029, Dim::MOLAR_MASS),
            ("3 kW", 3000.0, Dim::POWER),
            ("100 lbf", 444.82216152605, Dim::FORCE),
            ("2 lb", 0.90718474, Dim::MASS),
            ("30 psi", 206842.71879505083, Dim::PRESSURE),
            ("1 atm", 101325.0, Dim::PRESSURE),
            ("1 cP", 1e-3, Dim::DYNAMIC_VISCOSITY),
            ("2 mol", 2.0, Dim::AMOUNT),
            ("3.4e-3 1/K", 3.4e-3, Dim::EXPANSION),
            ("2 m⁴", 2.0, Dim::SECOND_MOMENT),
            ("1 s⁻¹", 1.0, Dim::FREQUENCY),
            ("80 kg/s", 80.0, Dim::MASS_FLOW),
            ("12 Pa/m", 12.0, Dim::PRESSURE_GRADIENT),
            ("1 mPa·s", 1e-3, Dim::DYNAMIC_VISCOSITY),
        ];
        for (text, si, dim) in cases {
            let q = Quantity::parse(text).unwrap_or_else(|e| panic!("{text}: {e}"));
            assert!(close(q.si, si) && q.dim == dim, "{text}: {q:?}");
        }
        // a step of one degree inside a unit; a temperature with its offset alone
        assert!(close(Quantity::parse("1 J/(kg·°C)").unwrap().si, 1.0));
        assert!(close(Quantity::parse_as("68 °F", Dim::TEMPERATURE).unwrap(), 293.15));
        assert!(close(Quantity::parse_as("-40 degF", Dim::TEMPERATURE).unwrap(), 233.15));
        assert!(close(Quantity::parse("9 W/(m·°F)").unwrap().si, 9.0 * 9.0 / 5.0));
        // the same unit with "/" twice, or the denominator after one "/"
        assert_eq!(parse_unit("kg/m/s").unwrap().1, Dim::DYNAMIC_VISCOSITY);
        assert_eq!(parse_unit("kg/m·s").unwrap().1, Dim::DYNAMIC_VISCOSITY);
        assert_eq!(parse_unit("N·s/m").unwrap().1, Dim([0, 1, -1, 0, 0, 0]));
        assert_eq!(parse_unit("(m/s)^2").unwrap().1, Dim([2, 0, -2, 0, 0, 0]));
        for bad in ["J/(kg·K", "J/kg·K)", "/s", "m^", "m/"] {
            assert!(parse_unit(bad).is_err(), "{bad}");
        }
        let e = parse_unit("KN").unwrap_err();
        assert!(e.contains("did you mean") && e.contains("kN") && e.contains("kn"), "{e}");
        // what Studio prints for a dimension reads back as it
        for d in [Dim::SPECIFIC_HEAT, Dim::CONDUCTIVITY, Dim::MOLAR_MASS, Dim::SECOND_MOMENT, Dim::KINEMATIC_VISCOSITY, Dim::FREQUENCY] {
            assert_eq!(parse_unit(&d.si_unit()).unwrap(), (1.0, d), "{}", d.si_unit());
        }
    }

    #[test]
    fn a_comma_is_a_decimal_mark_and_a_thousands_comma_is_refused() {
        assert_eq!(read_number("2,5").unwrap(), 2.5);
        assert_eq!(read_number("1,0").unwrap(), 1.0);
        assert_eq!(read_number("1,0000").unwrap(), 1.0, "four digits are a decimal");
        assert_eq!(read_number("-0,125").unwrap(), -0.125, "a leading zero is no thousands");
        let e = read_number("1,000").unwrap_err();
        assert!(e.contains("type 1000, or 1,0 for 1") && e.contains("a comma is a decimal mark here"), "{e}");
        assert!(read_number("12,345").unwrap_err().contains("type 12345, or 12.345 for the decimal number"));
        assert!(read_number("2,500").unwrap_err().contains("type 2500, or 2,5 for 2.5"));
        assert_eq!(read_number("1,000e3").unwrap(), 1000.0, "an exponent says it is a decimal");
        assert!(read_number("1,000.5").unwrap_err().contains("1000.5"));
        assert!(Quantity::parse("1,000 m").unwrap_err().contains("ambiguous"));
        assert!(close(Quantity::parse("2,5 kn").unwrap().si, 2.5 * 1852.0 / 3600.0));
        assert!(read_number("abc").is_err());
    }

    #[test]
    fn format() {
        assert_eq!(Quantity::format(6.1733333, "kn").unwrap(), "12 kn");
        assert_eq!(Quantity::format(15f64.to_radians(), "°").unwrap(), "15°");
        assert_eq!(Quantity::format(3e-5, "s").unwrap(), "3.000e-5 s");
        assert_eq!(Quantity::format(293.15, "°C").unwrap(), "20 °C");
        assert_eq!(Quantity::format(293.15, "°F").unwrap(), "68 °F");
        assert_eq!(Quantity::format(1005.0, "J/(kg·K)").unwrap(), "1005 J/(kg·K)");
        assert_eq!(Quantity { si: 1025.0, dim: Dim::DENSITY }.to_string(), "1025 kg/m³");
        assert_eq!(Dim::KINEMATIC_VISCOSITY.si_unit(), "m²/s");
        assert_eq!(Dim::FREQUENCY.si_unit(), "1/s");
        assert_eq!(Dim::MOLAR_MASS.si_unit(), "kg/mol");
        assert!(close(to_si(20.0, "°C").unwrap(), 293.15) && close(from_si(293.15, "°F").unwrap(), 68.0));
        assert!(close(to_si(3.0, "mm").unwrap(), 3e-3) && close(from_si(1.0, "km/h").unwrap(), 3.6));
        // the zero is what lies between the two, and only a temperature has one of its own
        assert!(close(zero_of("°C"), 273.15) && close(zero_of("°F"), to_si(0.0, "°F").unwrap()) && zero_of("K") == 0.0 && zero_of("mm") == 0.0);
    }

    #[test]
    fn presets_choose_units_for_kinds() {
        let si = Preferred::preset("SI").unwrap();
        assert!(si.by_quantity.is_empty());
        assert_eq!(si.preset_name(), "SI");
        let mm = Preferred::preset("SI (mm, km/h, °C, kN)").unwrap();
        assert_eq!(mm.unit_for(Dim::VELOCITY), Some("km/h"));
        assert_eq!(mm.unit_for(Dim::LENGTH), Some("mm"));
        assert_eq!(mm.unit_for(Dim::PRESSURE), None);
        assert_eq!(mm.preset_name(), "SI (mm, km/h, °C, kN)");
        let us = Preferred::preset("us").unwrap();
        assert_eq!(us.unit_for(Dim::PRESSURE), Some("psi"));
        assert_eq!(us.preset_name(), "US (ft, kn, °F, lbf, psi)");
        assert!(Preferred::preset("metric").is_none());
        // a changed preset is custom
        let mut p = mm;
        p.set("speed", "kn").unwrap();
        assert_eq!(p.preset_name(), "Custom");
    }

    #[test]
    fn a_unit_is_chosen_from_the_kinds_units() {
        let mut p = Preferred::default();
        p.set("Speeds", "KM/H").unwrap();
        p.set("temperature", "degF").unwrap();
        p.set("area", "ft2").unwrap();
        p.set("volume flow", "l/min").unwrap();
        p.set("mass flows", "KG/H").unwrap();
        assert_eq!(p.by_quantity["speed"], "km/h");
        assert_eq!(p.by_quantity["temperature"], "°F");
        assert_eq!(p.by_quantity["area"], "ft²");
        assert_eq!([&p.by_quantity["volume flow"], &p.by_quantity["mass flow"]], ["L/min", "kg/h"]);
        let e = p.set("speed", "N").unwrap_err();
        assert!(e.contains("m/s, km/h, kn"), "{e}");
        let e = p.set("colour", "red").unwrap_err();
        assert!(e.contains("length, speed"), "{e}");
        p.set("speed", "default").unwrap();
        assert!(!p.by_quantity.contains_key("speed"));
    }

    #[test]
    fn every_choice_is_a_unit_of_its_kind_and_shown_in_it() {
        for k in KINDS {
            for c in k.choices {
                let (f, d) = parse_unit(c).unwrap_or_else(|e| panic!("{c}: {e}"));
                assert_eq!(d, k.dim, "{c}");
                assert!(f > 0.0);
            }
            assert_eq!(parse_unit(k.si).unwrap().1, k.dim);
        }
        let us = Preferred::preset("US (ft, kn, °F, lbf, psi)").unwrap();
        assert_eq!(us.shown_in("m/s"), "kn");
        assert_eq!(us.shown_in("mm"), "ft");
        assert_eq!(us.shown_in("°C"), "°F");
        assert_eq!(us.shown_in("kg/m³"), "kg/m³", "no unit chosen for a density");
        assert_eq!(us.shown_in(""), "");
        assert_eq!(us.shown_in("%"), "%");
        assert!((from_si(1.0, "ft").unwrap() - 3.280839895).abs() < 1e-8);
        assert!((from_si(293.15, "°F").unwrap() - 68.0).abs() < 1e-9);
        assert!((from_si(1e5, "psi").unwrap() - 14.5037738).abs() < 1e-6);
        // a thread may have units of its own; the others keep theirs, and so does it afterwards
        let here = preferring(us, || (shown_in("m/s").to_string(), preferred_for(Dim::LENGTH), std::thread::spawn(|| shown_in("m/s").to_string()).join().unwrap()));
        assert_eq!(here, ("kn".to_string(), Some("ft"), "m/s".to_string()));
        assert_eq!((shown_in("m/s"), active()), ("m/s", Preferred::default()));
    }

    #[test]
    fn examples_say_what_a_unit_comes_to() {
        let speed = kind_named("speed").unwrap();
        assert_eq!(speed.example("km/h"), "1 m/s = 3.6 km/h");
        assert_eq!(kind_named("length").unwrap().example("ft"), "1 m = 3.281 ft");
        assert_eq!(kind_named("temperature").unwrap().example("°C"), "300 K = 26.85 °C");
        let flow = kind_named("Volume flow").unwrap();
        assert_eq!([flow.example("L/min"), flow.example("ft³/min"), flow.example("gpm")], ["1 m³/s = 60000 L/min", "1 m³/s = 2119 ft³/min", "1 m³/s = 15850 gpm"]);
    }
}
