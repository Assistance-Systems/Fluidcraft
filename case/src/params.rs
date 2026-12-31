// SPDX-License-Identifier: AGPL-3.0-or-later
//! Global parameters and expressions with units ("Global parameters" in STAR-CCM+, "Named
//! expressions" and "Input parameters" in Fluent).
//!
//! A [`Parameter`] is a named value typed as text: `12 m/s`, `5 deg`, `0.5 * ${U_inf}`. A
//! [`Binding`] ties a number in the case (a tree node and a field in it) to an expression, so
//! the number follows the parameters. Values are SI, and dimensions are tracked through the
//! arithmetic, so a speed cannot end up where a pressure belongs.
//!
//! The language: numbers with an optional unit right after them (`12 m/s`, `60 km/h`, `3 in`,
//! `9.81 m/s^2`, `20 °C`, `5 %`), `+ - * / ^`, parentheses, unary minus, the functions
//! [`FUNCTIONS`], the constants `pi` and `e`, and parameters as `${Name}`, `$Name` or a bare
//! `Name` when it is one word. A unit is read only right after a number, and its parts are
//! joined without spaces (`m/s`, `kg/m3`, `N·m`): `2 m / t` divides by a parameter `t`, while
//! `2 m/t` is metres per tonne. `${t}` is always the parameter.
//!
//! Conditions, as in the field functions of the results: `c ? a : b` is `a` where `c` is true and
//! `b` where it is not, `< <= > >= == !=` compare two values of the same kind (or one with 0), and
//! `&& || !` join comparisons. A condition is a plain number, 1 or 0; any number but 0 is true.
//!
//! The same language writes the functions of the position and the time that a boundary's values can
//! follow ([`crate::function`]): [`parse_in`] reads the variables' names, and [`Expr::fast`] makes
//! plain arithmetic of the expression for the solver.

use crate::objects::named;
use crate::units::{parse_unit, superscript, to_si, Dim, Quantity};
use serde::{Deserialize, Serialize};
use serde_json::{json, Value};
use std::collections::HashMap;
use std::fmt;

mod fast;
pub use fast::Fast;

/// A named value ("Global parameter"), e.g. `U_inf = 12 m/s`.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct Parameter {
    pub name: String,
    /// What was typed: `12 m/s`, `5 deg`, `0.5 * ${U_inf}`.
    pub expression: String,
    #[serde(default, skip_serializing_if = "String::is_empty")]
    pub description: String,
}

named!(Parameter);

impl Parameter {
    pub fn new(name: impl Into<String>, expression: impl Into<String>) -> Parameter {
        Parameter { name: name.into(), expression: expression.into(), description: String::new() }
    }
}

/// A number in the case that follows an expression ("Bound value", the ƒx of a field): `field`
/// of tree node `node`, e.g. `speed` of `regions/Tunnel/Inlet`.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct Binding {
    /// Tree node: `regions/Tunnel/Inlet`, `physics/Fluid`, `materials/Air`,
    /// `stopping/Flow-throughs`, `solvers/solver`, or `tunnel` (the wind tunnel's settings).
    pub node: String,
    /// Field of the node, dotted for a part of it: `speed`, `direction.0`,
    /// `initial.velocity.2`, `time_step`.
    pub field: String,
    pub expression: String,
}

impl Binding {
    pub fn is_at(&self, node: &str, field: &str) -> bool {
        self.node.trim_matches('/') == node.trim_matches('/') && self.field == field
    }
}

/// The functions an expression can call.
pub const FUNCTIONS: [&str; 18] = ["sin", "cos", "tan", "asin", "acos", "atan", "atan2", "sqrt", "exp", "ln", "log10", "abs", "min", "max", "pow", "floor", "ceil", "round"];

fn arity(f: &str) -> (usize, usize) {
    match f {
        "atan2" | "pow" => (2, 2),
        "min" | "max" => (1, usize::MAX),
        _ => (1, 1),
    }
}

/// True for a name usable bare in an expression: letters, digits and `_`, not starting with a
/// digit.
pub fn is_word(name: &str) -> bool {
    let mut c = name.chars();
    c.next().is_some_and(|f| f.is_alphabetic() || f == '_') && c.all(|x| x.is_alphanumeric() || x == '_')
}

/// True for the names of functions and constants, which no parameter can take.
pub fn is_reserved(name: &str) -> bool {
    matches!(name, "pi" | "π" | "e" | "log") || FUNCTIONS.contains(&name)
}

/// Check a parameter name: not empty, without `/ $ { }`, and not a function or a constant.
/// Returns it trimmed.
pub fn check_name(name: &str) -> Result<String, String> {
    let n = name.trim();
    if n.is_empty() {
        return Err("a parameter needs a name".into());
    }
    if let Some(c) = n.chars().find(|c| matches!(c, '/' | '$' | '{' | '}')) {
        return Err(format!("a parameter name cannot contain \"{c}\"; letters, digits and _ make a name you can write bare in expressions (U_inf)"));
    }
    if is_reserved(n) {
        return Err(format!("\"{n}\" is a function or constant of the expressions; pick another name"));
    }
    Ok(n.to_string())
}

/// How an expression writes a parameter.
pub fn reference(name: &str) -> String {
    format!("${{{name}}}")
}

// ---------------------------------------------------------------- errors

/// What is wrong with an expression, where, and what to write instead.
#[derive(Clone, Debug, PartialEq)]
pub struct ExprError {
    pub message: String,
    /// What to write instead; may be empty.
    pub hint: String,
    /// Characters `start..end` of the expression the error is about (counted in chars, not
    /// bytes).
    pub start: usize,
    pub end: usize,
}

impl fmt::Display for ExprError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{}", self.message)?;
        if !self.hint.is_empty() {
            write!(f, "; {}", self.hint)?;
        }
        Ok(())
    }
}

fn err(message: impl Into<String>, hint: impl Into<String>, start: usize, end: usize) -> ExprError {
    ExprError { message: message.into(), hint: hint.into(), start, end }
}

/// The SI unit of dimension `d`, by its name where it has one: "m/s", "Pa", "N·m", "Pa·s".
pub fn unit_of(d: Dim) -> String {
    let named = [
        (Dim::PRESSURE, "Pa"),
        (Dim::FORCE, "N"),
        (Dim::MOMENT, "N·m"),
        (Dim::DYNAMIC_VISCOSITY, "Pa·s"),
        (Dim::ANGULAR_VELOCITY, "rad/s"),
        (Dim::POWER, "W"),
        (Dim::HEAT_FLUX, "W/m²"),
        (Dim::POWER_DENSITY, "W/m³"),
        (Dim::SPECIFIC_HEAT, "J/(kg·K)"),
        (Dim::CONDUCTIVITY, "W/(m·K)"),
        (Dim::HEAT_TRANSFER_COEFFICIENT, "W/(m²·K)"),
        (Dim::PRESSURE_GRADIENT, "Pa/m"),
    ];
    named.iter().find(|(x, _)| *x == d).map(|(_, n)| n.to_string()).unwrap_or_else(|| d.si_unit())
}

/// A value in SI with its unit, 4 significant digits: "12 m/s", "240 Pa", "0.05".
pub fn format(q: Quantity) -> String {
    let u = unit_of(q.dim);
    if u.is_empty() {
        show(q.si)
    } else {
        format!("{} {u}", show(q.si))
    }
}

/// A dimension in words with its SI unit: "a speed (m/s)".
pub fn describe_dim(d: Dim) -> String {
    let w = d.describe();
    let u = unit_of(d);
    if u.is_empty() || w.starts_with("a quantity in") {
        w
    } else {
        format!("{w} ({u})")
    }
}

/// A number with 4 significant digits, the way values are shown.
pub fn show(si: f64) -> String {
    let s = Quantity { si, dim: Dim::NONE }.to_string();
    s.trim().to_string()
}

// ---------------------------------------------------------------- parsing

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Style {
    Braced,
    Dollar,
    Bare,
}

#[derive(Clone, Debug, PartialEq)]
enum Node {
    Num { q: Quantity, unit: bool },
    Const(f64),
    Ref { name: String, style: Style },
    /// One of the variables the expression was read with ([`parse_in`]), by its place among them.
    Var(usize),
    Neg(Box<Expr>),
    Not(Box<Expr>),
    /// `+ - * / ^`, the comparisons `< ≤ > ≥ = ≠`, `&` (and) and `|` (or).
    Bin { op: char, at: (usize, usize), l: Box<Expr>, r: Box<Expr> },
    /// The condition, the value where it is true and the one where it is not.
    Choice { of: Box<[Expr; 3]>, at: (usize, usize) },
    Call { name: &'static str, args: Vec<Expr> },
}

/// A parsed expression.
#[derive(Clone, Debug, PartialEq)]
pub struct Expr {
    node: Node,
    start: usize,
    end: usize,
}

#[derive(Clone, Debug, PartialEq)]
enum Tok {
    Num(f64),
    Word(String),
    Ref(String, Style),
    Op(char),
    End,
}

struct Parser<'a> {
    s: Vec<char>,
    pos: usize,
    depth: usize,
    /// Words that are variables here, never parameters or units ([`parse_in`]).
    variables: &'a [&'a str],
}

/// Unit spellings that are not units here, with the one to write.
const SPELLINGS: &[(&str, &str)] = &[
    ("sec", "s"),
    ("secs", "s"),
    ("second", "s"),
    ("seconds", "s"),
    ("meter", "m"),
    ("meters", "m"),
    ("metre", "m"),
    ("metres", "m"),
    ("degree", "deg"),
    ("degrees", "deg"),
    ("knot", "kn"),
    ("knots", "kn"),
    ("kmh", "km/h"),
    ("kph", "km/h"),
    ("mps", "m/s"),
    ("hour", "h"),
    ("hours", "h"),
    ("hr", "h"),
    ("minute", "min"),
    ("minutes", "min"),
    ("inch", "in"),
    ("inches", "in"),
    ("foot", "ft"),
    ("feet", "ft"),
    ("C", "°C"),
    ("celsius", "°C"),
    ("kelvin", "K"),
    ("pascal", "Pa"),
    ("radian", "rad"),
    ("radians", "rad"),
    ("gram", "g"),
    ("grams", "g"),
    ("tonne", "t"),
    ("tonnes", "t"),
    ("newton", "N"),
    ("newtons", "N"),
    ("litre", "L"),
    ("liter", "L"),
    ("l", "L"),
];

impl Parser<'_> {
    fn ws(&self, mut i: usize) -> usize {
        while self.s.get(i).is_some_and(|c| c.is_whitespace()) {
            i += 1;
        }
        i
    }

    fn text(&self, a: usize, b: usize) -> String {
        self.s[a.min(self.s.len())..b.min(self.s.len())].iter().collect()
    }

    /// The token at `i` (no white space there) and where it ends.
    fn lex(&self, i: usize) -> Result<(Tok, usize), ExprError> {
        let s = &self.s;
        let Some(&c) = s.get(i) else { return Ok((Tok::End, i)) };
        if c.is_ascii_digit() || (c == '.' && s.get(i + 1).is_some_and(|d| d.is_ascii_digit())) {
            return self.number(i);
        }
        if c == '$' {
            return self.dollar(i);
        }
        if c.is_alphabetic() || c == '_' {
            let mut j = i;
            while s.get(j).is_some_and(|c| c.is_alphanumeric() || *c == '_') {
                j += 1;
            }
            return Ok((Tok::Word(self.text(i, j)), j));
        }
        let op = match c {
            '+' | '-' | '/' | '^' | '(' | ')' | ',' => c,
            '−' => '-',
            '×' | '·' | '⋅' => '*',
            '÷' => '/',
            '*' if s.get(i + 1) == Some(&'*') => return Ok((Tok::Op('^'), i + 2)),
            '*' => '*',
            // a comparison or a condition's sign of two characters is one operator
            '<' | '>' | '=' | '!' if s.get(i + 1) == Some(&'=') => {
                let op = match c {
                    '<' => '≤',
                    '>' => '≥',
                    '=' => '=',
                    _ => '≠',
                };
                return Ok((Tok::Op(op), i + 2));
            }
            '&' | '|' if s.get(i + 1) == Some(&c) => return Ok((Tok::Op(c), i + 2)),
            '&' | '|' => return Err(err(format!("unexpected \"{c}\""), "write && for and, || for or", i, i + 1)),
            '<' | '>' | '≤' | '≥' | '≠' | '!' | '?' | ':' => c,
            '=' => return Err(err("an expression has no \"=\"", "write only the value, e.g. 0.5 * ${U_inf}; == compares two values", i, i + 1)),
            '{' | '}' => return Err(err(format!("unexpected \"{c}\""), "write a parameter as ${Name}", i, i + 1)),
            _ => return Err(err(format!("unexpected \"{c}\""), "use numbers with units, + - * / ^, ( ), functions such as sqrt(x) and parameters as ${Name}", i, i + 1)),
        };
        Ok((Tok::Op(op), i + 1))
    }

    fn number(&self, i: usize) -> Result<(Tok, usize), ExprError> {
        let s = &self.s;
        let digits = |mut j: usize| {
            while s.get(j).is_some_and(|d| d.is_ascii_digit()) {
                j += 1;
            }
            j
        };
        let mut j = digits(i);
        let mut text = self.text(i, j);
        // a decimal point, or a decimal comma outside a function's parentheses ("2,5 m")
        let comma = self.depth == 0 && j > i && s.get(j) == Some(&',') && s.get(j + 1).is_some_and(|d| d.is_ascii_digit());
        if s.get(j) == Some(&'.') || comma {
            text.push('.');
            let k = digits(j + 1);
            // "1,000" may mean 1000 or 1: refused, as typed numbers are
            if comma && k - j == 4 && !matches!(s.get(k), Some('.' | ',' | 'e' | 'E')) {
                if let Err(m) = crate::units::read_number(&self.text(i, k)) {
                    let (message, hint) = m.split_once(": ").unwrap_or((m.as_str(), ""));
                    return Err(err(message, hint, i, k));
                }
            }
            text.push_str(&self.text(j + 1, k));
            j = k;
        }
        if matches!(s.get(j), Some('e' | 'E')) {
            let k = if matches!(s.get(j + 1), Some('+' | '-')) { j + 2 } else { j + 1 };
            if s.get(k).is_some_and(|d| d.is_ascii_digit()) {
                let m = digits(k);
                text.push('e');
                text.push_str(&self.text(j + 1, m));
                j = m;
            }
        }
        let v: f64 = text.parse().map_err(|_| err(format!("\"{}\" is not a number", self.text(i, j)), "", i, j))?;
        Ok((Tok::Num(v), j))
    }

    fn dollar(&self, i: usize) -> Result<(Tok, usize), ExprError> {
        let s = &self.s;
        if s.get(i + 1) == Some(&'{') {
            return match s[i + 2..].iter().position(|&c| c == '}') {
                Some(k) => {
                    let name = self.text(i + 2, i + 2 + k).trim().to_string();
                    if name.is_empty() {
                        return Err(err("\"${}\" names no parameter", "write its name inside: ${U_inf}", i, i + 3 + k));
                    }
                    Ok((Tok::Ref(name, Style::Braced), i + 3 + k))
                }
                None => Err(err("\"${\" is not closed", "write a parameter as ${Name}", i, s.len())),
            };
        }
        let mut j = i + 1;
        while s.get(j).is_some_and(|c| c.is_alphanumeric() || *c == '_') {
            j += 1;
        }
        if j == i + 1 {
            return Err(err("a \"$\" without a name", "write a parameter as ${Name} or $Name", i, i + 1));
        }
        Ok((Tok::Ref(self.text(i + 1, j), Style::Dollar), j))
    }

    fn peek(&self) -> Result<(Tok, usize, usize), ExprError> {
        let i = self.ws(self.pos);
        let (t, e) = self.lex(i)?;
        Ok((t, i, e))
    }

    /// The whole of an expression: a sum, or a choice between two.
    fn expr(&mut self) -> Result<Expr, ExprError> {
        let c = self.either()?;
        let (Tok::Op('?'), a, b) = self.peek()? else { return Ok(c) };
        self.pos = b;
        let yes = self.expr()?;
        match self.peek()? {
            (Tok::Op(':'), _, e) => self.pos = e,
            (_, x, y) => return Err(err("a choice without its \":\"", "write condition ? value : other value, e.g. ${U} > 10 m/s ? 2 : 1", x, y.max(x + 1))),
        }
        let no = self.expr()?;
        Ok(Expr { start: c.start, end: no.end, node: Node::Choice { of: Box::new([c, yes, no]), at: (a, b) } })
    }

    fn either(&mut self) -> Result<Expr, ExprError> {
        self.joined('|', Self::both)
    }

    fn both(&mut self) -> Result<Expr, ExprError> {
        self.joined('&', |p| p.compared(&['=', '≠'], |p| p.compared(&['<', '≤', '>', '≥'], Self::sum)))
    }

    /// Conditions joined by `op`, each read by `next`.
    fn joined(&mut self, op: char, next: impl Fn(&mut Self) -> Result<Expr, ExprError>) -> Result<Expr, ExprError> {
        let mut l = next(self)?;
        while let (Tok::Op(o), a, b) = self.peek()? {
            if o != op {
                break;
            }
            self.pos = b;
            let r = next(self)?;
            l = bin(op, (a, b), l, r);
        }
        Ok(l)
    }

    /// Two values compared by one of `ops`, each read by `next`; or one value alone.
    fn compared(&mut self, ops: &[char], next: impl Fn(&mut Self) -> Result<Expr, ExprError>) -> Result<Expr, ExprError> {
        let l = next(self)?;
        let (Tok::Op(op), a, b) = self.peek()? else { return Ok(l) };
        if !ops.contains(&op) {
            return Ok(l);
        }
        self.pos = b;
        let r = next(self)?;
        match self.peek()? {
            (Tok::Op(o), x, y) if ops.contains(&o) => Err(err("a comparison takes two values", "join two comparisons with &&, e.g. 1 m < z && z < 2 m", x, y)),
            _ => Ok(bin(op, (a, b), l, r)),
        }
    }

    fn sum(&mut self) -> Result<Expr, ExprError> {
        let mut l = self.term()?;
        loop {
            match self.peek()? {
                (Tok::Op(op @ ('+' | '-')), a, b) => {
                    self.pos = b;
                    let r = self.term()?;
                    l = bin(op, (a, b), l, r);
                }
                _ => return Ok(l),
            }
        }
    }

    fn term(&mut self) -> Result<Expr, ExprError> {
        let mut l = self.unary()?;
        loop {
            match self.peek()? {
                (Tok::Op(op @ ('*' | '/')), a, b) => {
                    self.pos = b;
                    let r = self.unary()?;
                    l = bin(op, (a, b), l, r);
                }
                (t @ (Tok::Num(_) | Tok::Word(_) | Tok::Ref(..) | Tok::Op('(')), a, b) => return Err(self.missing_operator(&l, &t, a, b)),
                _ => return Ok(l),
            }
        }
    }

    fn missing_operator(&self, before: &Expr, t: &Tok, a: usize, b: usize) -> ExprError {
        let what = self.text(a, b);
        if let (Node::Num { unit: false, .. }, Tok::Word(w)) = (&before.node, t) {
            let num = self.text(before.start, before.end);
            let hint = match SPELLINGS.iter().find(|(s, _)| *s == w.as_str() || (w.len() > 2 && s.eq_ignore_ascii_case(w))) {
                Some((_, u)) => format!("write {num} {u}"),
                None => format!("to multiply by a parameter write {num} * {w}; units look like 12 m/s, 60 km/h or 5 deg"),
            };
            return err(format!("\"{w}\" is not a unit"), hint, a, b);
        }
        err(format!("missing an operator before \"{what}\""), "write * to multiply, e.g. 2 * ${U_inf}", a, b)
    }

    fn unary(&mut self) -> Result<Expr, ExprError> {
        match self.peek()? {
            (Tok::Op('-'), a, b) => {
                self.pos = b;
                let x = self.unary()?;
                Ok(Expr { start: a, end: x.end, node: Node::Neg(Box::new(x)) })
            }
            (Tok::Op('!'), a, b) => {
                self.pos = b;
                let x = self.unary()?;
                Ok(Expr { start: a, end: x.end, node: Node::Not(Box::new(x)) })
            }
            (Tok::Op('+'), _, b) => {
                self.pos = b;
                self.unary()
            }
            _ => self.power(),
        }
    }

    fn power(&mut self) -> Result<Expr, ExprError> {
        let base = self.primary()?;
        match self.peek()? {
            (Tok::Op('^'), a, b) => {
                self.pos = b;
                let e = self.unary()?;
                Ok(bin('^', (a, b), base, e))
            }
            _ => Ok(base),
        }
    }

    fn primary(&mut self) -> Result<Expr, ExprError> {
        let (t, a, b) = self.peek()?;
        match t {
            Tok::Num(v) => {
                self.pos = b;
                let (q, unit) = self.unit(v)?;
                Ok(Expr { node: Node::Num { q, unit }, start: a, end: self.pos })
            }
            Tok::Ref(name, style) => {
                self.pos = b;
                Ok(Expr { node: Node::Ref { name, style }, start: a, end: b })
            }
            Tok::Word(w) => {
                self.pos = b;
                if let (Tok::Op('('), _, open) = self.peek()? {
                    return self.call(w, a, b, open);
                }
                let node = match w.as_str() {
                    v if self.variables.contains(&v) => Node::Var(self.variables.iter().position(|x| *x == v).unwrap_or_default()),
                    "pi" | "π" => Node::Const(std::f64::consts::PI),
                    "e" => Node::Const(std::f64::consts::E),
                    f if FUNCTIONS.contains(&f) || f == "log" => return Err(err(format!("{f} is a function"), format!("write {f}(x)"), a, b)),
                    _ => Node::Ref { name: w, style: Style::Bare },
                };
                Ok(Expr { node, start: a, end: b })
            }
            Tok::Op('(') => {
                self.pos = b;
                self.depth += 1;
                let mut e = self.expr()?;
                match self.peek()? {
                    (Tok::Op(')'), _, c) => {
                        self.pos = c;
                        self.depth -= 1;
                        e.start = a;
                        e.end = c;
                        Ok(e)
                    }
                    (_, x, y) => Err(err("missing \")\"", format!("close the \"(\" at character {}", a + 1), x, y.max(x + 1))),
                }
            }
            Tok::End => Err(err("a value is missing at the end", "finish the expression, e.g. 2 * ${U_inf}", a, a)),
            Tok::Op(c) => Err(err(format!("a value is missing before \"{c}\""), "", a, b)),
        }
    }

    fn call(&mut self, w: String, a: usize, b: usize, open: usize) -> Result<Expr, ExprError> {
        let Some(&name) = FUNCTIONS.iter().find(|f| **f == w) else {
            let hint = if w == "log" {
                "write ln(x) for the natural logarithm or log10(x) for base 10".to_string()
            } else if let Some(n) = closest(&w, FUNCTIONS.iter().copied()) {
                format!("did you mean {n}()?")
            } else {
                format!("the functions are {}", FUNCTIONS.join(", "))
            };
            return Err(err(format!("there is no function \"{w}\""), hint, a, b));
        };
        self.pos = open;
        self.depth += 1;
        let mut args = vec![];
        if let (Tok::Op(')'), _, c) = self.peek()? {
            return Err(err(format!("{name}() needs a value"), format!("write e.g. {name}(${{x}})"), a, c));
        }
        loop {
            args.push(self.expr()?);
            match self.peek()? {
                (Tok::Op(','), _, c) => self.pos = c,
                (Tok::Op(')'), _, c) => {
                    self.pos = c;
                    self.depth -= 1;
                    break;
                }
                (_, x, y) => return Err(err(format!("missing \")\" after the values of {name}("), "separate values with commas, e.g. max(1, 2)", x, y.max(x + 1))),
            }
        }
        let (lo, hi) = arity(name);
        if args.len() < lo || args.len() > hi {
            let want = match (lo, hi) {
                (1, 1) => "one value".to_string(),
                (2, 2) => "two values".to_string(),
                _ => "one or more values".to_string(),
            };
            let example = match name {
                "atan2" => " (y, x)",
                "pow" => " (x, n)",
                _ => "",
            };
            return Err(err(format!("{name} takes {want}{example}, not {}", args.len()), "", a, self.pos));
        }
        Ok(Expr { node: Node::Call { name, args }, start: a, end: self.pos })
    }

    /// The unit right after a number, if any: the number's value in SI and whether it had one.
    fn unit(&mut self, v: f64) -> Result<(Quantity, bool), ExprError> {
        let plain = Ok((Quantity { si: v, dim: Dim::NONE }, false));
        let start = self.ws(self.pos);
        let Some((first, mut end)) = self.unit_term(start) else { return plain };
        let Ok((mut f, mut d)) = parse_unit(&first) else { return plain };
        let mut alone = true;
        loop {
            // "m/s", "N*m": nothing between; "N · m" may have spaces
            let (op, k) = match self.s.get(end) {
                Some('/') => ('/', end + 1),
                Some('*') if self.s.get(end + 1) != Some(&'*') => ('*', end + 1),
                _ => {
                    let j = self.ws(end);
                    match self.s.get(j) {
                        Some('·' | '⋅') => ('*', self.ws(j + 1)),
                        _ => break,
                    }
                }
            };
            // "J/(kg·K)": a unit in brackets after "/"
            let next = if op == '/' && self.s.get(k) == Some(&'(') { self.unit_group(k) } else { self.unit_term(k) };
            let Some((t, e)) = next else { break };
            let Ok((ff, dd)) = parse_unit(&t) else { break };
            let k = if op == '/' { -1 } else { 1 };
            f *= ff.powi(k);
            d = combine(d, dd, k).ok_or_else(|| err("the unit has too high powers", "", start, e))?;
            end = e;
            alone = false;
        }
        self.pos = end;
        // "20 °C" and "68 °F" alone are temperatures with their offset
        let si = if alone { to_si(v, &first).unwrap_or(v * f) } else { v * f };
        Ok((Quantity { si, dim: d }, true))
    }

    /// A unit in brackets at `i` ("(kg·K)") and where it ends; None when what is in the brackets
    /// is not a unit (`(${L} * 2)` is a group of the expression).
    fn unit_group(&self, i: usize) -> Option<(String, usize)> {
        let close = (i + 1..self.s.len()).find(|&j| self.s[j] == ')')?;
        let inner = self.text(i + 1, close);
        let unit_char = |c: char| c.is_alphanumeric() || c.is_whitespace() || superscript(c).is_some() || matches!(c, '^' | '-' | '·' | '⋅' | '*' | '/' | '°' | '%');
        if inner.trim().is_empty() || !inner.chars().all(unit_char) {
            return None;
        }
        let t = format!("({inner})");
        parse_unit(&t).ok().map(|_| (t, close + 1))
    }

    /// A unit word at `i` with its power (`m`, `m2`, `s^2`, `m³`, `°`, `%`) and where it ends.
    fn unit_term(&self, i: usize) -> Option<(String, usize)> {
        let s = &self.s;
        match *s.get(i)? {
            '%' => return Some(("%".into(), i + 1)),
            '°' if matches!(s.get(i + 1), Some('C' | 'F')) && !s.get(i + 2).is_some_and(|c| c.is_alphanumeric()) => return Some((self.text(i, i + 2), i + 2)),
            '°' => return Some(("°".into(), i + 1)),
            c if c.is_alphabetic() => {}
            _ => return None,
        }
        let mut j = i;
        while s.get(j).is_some_and(|c| c.is_alphabetic()) {
            j += 1;
        }
        let mut t = self.text(i, j);
        match s.get(j) {
            Some('^') => {
                let k0 = if s.get(j + 1) == Some(&'-') { j + 2 } else { j + 1 };
                let mut k = k0;
                while s.get(k).is_some_and(|d| d.is_ascii_digit()) {
                    k += 1;
                }
                if k > k0 {
                    t.push_str(&self.text(j, k));
                    j = k;
                }
            }
            Some(c) if superscript(*c).is_some() => {
                while let Some(c) = s.get(j).filter(|c| superscript(**c).is_some()) {
                    t.push(*c);
                    j += 1;
                }
            }
            Some(c) if c.is_ascii_digit() => {
                let k = j;
                while s.get(j).is_some_and(|d| d.is_ascii_digit()) {
                    j += 1;
                }
                t.push_str(&self.text(k, j));
            }
            _ => {}
        }
        // a word that goes on (U_inf, m2x) is a name, not a unit, and so is a variable (t is no tonne)
        if s.get(j).is_some_and(|c| c.is_alphanumeric() || *c == '_') || self.variables.contains(&t.as_str()) {
            return None;
        }
        Some((t, j))
    }
}

fn bin(op: char, at: (usize, usize), l: Expr, r: Expr) -> Expr {
    Expr { start: l.start, end: r.end, node: Node::Bin { op, at, l: Box::new(l), r: Box::new(r) } }
}

/// `a` times `b` to the power `k`, or `None` when a power overflows.
fn combine(a: Dim, b: Dim, k: i32) -> Option<Dim> {
    a.times(b, k)
}

/// Parse an expression.
pub fn parse(text: &str) -> Result<Expr, ExprError> {
    parse_in(text, &[])
}

/// Parse an expression in which the words `variables` stand for values that change (the position,
/// the time): bare, they are never a parameter or a unit. `${x}` is the parameter all the same.
pub fn parse_in(text: &str, variables: &[&str]) -> Result<Expr, ExprError> {
    if text.trim().is_empty() {
        return Err(err("there is no value", "write a number with its unit, e.g. 12 m/s, or an expression such as 0.5 * ${U_inf}", 0, 0));
    }
    let mut p = Parser { s: text.chars().collect(), pos: 0, depth: 0, variables };
    let e = p.expr()?;
    match p.peek()? {
        (Tok::End, _, _) => Ok(e),
        (Tok::Op(':'), a, b) => Err(err("a \":\" without its \"?\"", "write condition ? value : other value", a, b)),
        (Tok::Op(')'), a, b) => Err(err("a \")\" without its \"(\"", "remove it, or add \"(\" where the group starts", a, b)),
        (Tok::Op(','), a, b) => Err(err("a comma outside a function", "write decimals with a point (2.5), and commas only between a function's values: max(1, 2)", a, b)),
        (_, a, b) => Err(err(format!("unexpected \"{}\"", p.text(a, b)), "", a, b)),
    }
}

// ---------------------------------------------------------------- evaluation

type Lookup<'a> = &'a dyn Fn(&str) -> Result<Quantity, (String, String)>;

impl Expr {
    /// The parameters it uses, in order, with where they are written.
    fn refs(&self, out: &mut Vec<(String, usize, usize, Style)>) {
        match &self.node {
            Node::Ref { name, style } => out.push((name.clone(), self.start, self.end, *style)),
            Node::Neg(x) | Node::Not(x) => x.refs(out),
            Node::Bin { l, r, .. } => {
                l.refs(out);
                r.refs(out);
            }
            Node::Choice { of, .. } => of.iter().for_each(|a| a.refs(out)),
            Node::Call { args, .. } => args.iter().for_each(|a| a.refs(out)),
            Node::Num { .. } | Node::Const(_) | Node::Var(_) => {}
        }
    }

    /// The value, with `lookup` giving each parameter's (or why it has none: message, hint).
    pub fn eval(&self, lookup: Lookup) -> Result<Quantity, ExprError> {
        self.eval_in(lookup, &[])
    }

    /// The value with the variables' `values` ([`parse_in`]). A value that is not known (NaN) is
    /// carried along with its kind: what comes of it is not known either, but for its units, which
    /// are checked all the way.
    pub fn eval_in(&self, lookup: Lookup, values: &[Quantity]) -> Result<Quantity, ExprError> {
        self.work_out(true, lookup, values)
    }

    /// [`Expr::eval_in`] of a part whose value `counts`. One that does not (what a condition leaves
    /// out) may have none, as 1 / x where x is 0: that is NaN then, and only its kind matters.
    fn work_out(&self, counts: bool, lookup: Lookup, values: &[Quantity]) -> Result<Quantity, ExprError> {
        let here = |m: String, h: String| err(m, h, self.start, self.end);
        let q = match &self.node {
            Node::Num { q, .. } => *q,
            Node::Const(v) => Quantity { si: *v, dim: Dim::NONE },
            Node::Ref { name, .. } => lookup(name).map_err(|(m, h)| here(m, h))?,
            Node::Var(i) => *values.get(*i).ok_or_else(|| here("it has no value here".into(), String::new()))?,
            Node::Neg(x) => {
                let v = x.work_out(counts, lookup, values)?;
                Quantity { si: -v.si, dim: v.dim }
            }
            Node::Not(x) => truth(x.condition(counts, lookup, values)?.map(|t| !t)),
            Node::Choice { of, at } => {
                let [c, yes, no] = &**of;
                let c = c.condition(counts, lookup, values)?;
                let (a, b) = (yes.work_out(counts && c != Some(false), lookup, values)?, no.work_out(counts && c != Some(true), lookup, values)?);
                if a.dim != b.dim {
                    return Err(err(format!("a choice between {} and {}", describe_dim(a.dim), describe_dim(b.dim)), mismatch_hint(a, b), at.0, at.1));
                }
                Quantity { si: c.map_or(f64::NAN, |c| if c { a.si } else { b.si }), dim: a.dim }
            }
            Node::Bin { op: op @ ('&' | '|'), l, r, .. } => {
                // what decides alone leaves the other without a say
                let decides = *op == '|';
                let a = l.condition(counts, lookup, values)?;
                let b = r.condition(counts && a != Some(decides), lookup, values)?;
                truth(if a == Some(decides) || b == Some(decides) { Some(decides) } else { a.and(b) })
            }
            Node::Bin { op: op @ ('<' | '≤' | '>' | '≥' | '=' | '≠'), at, l, r } => {
                let (x, y) = (l.work_out(counts, lookup, values)?, r.work_out(counts, lookup, values)?);
                // 0 is the same in every unit
                let nothing = |e: &Expr| matches!(e.node, Node::Num { q, unit: false } if q.si == 0.0);
                if x.dim != y.dim && !nothing(l) && !nothing(r) {
                    return Err(err(format!("cannot compare {} with {}", describe_dim(x.dim), describe_dim(y.dim)), mismatch_hint(x, y), at.0, at.1));
                }
                truth((!x.si.is_nan() && !y.si.is_nan()).then(|| compare(*op, x.si, y.si)))
            }
            Node::Bin { op, at, l, r } => {
                let (x, y) = (l.work_out(counts, lookup, values)?, r.work_out(counts, lookup, values)?);
                let at_op = |m: String, h: String| err(m, h, at.0, at.1);
                match op {
                    '+' | '-' => {
                        if x.dim != y.dim {
                            let m = if *op == '+' {
                                format!("cannot add {} and {}", describe_dim(x.dim), describe_dim(y.dim))
                            } else {
                                format!("cannot subtract {} from {}", describe_dim(y.dim), describe_dim(x.dim))
                            };
                            return Err(at_op(m, mismatch_hint(x, y)));
                        }
                        Quantity { si: if *op == '+' { x.si + y.si } else { x.si - y.si }, dim: x.dim }
                    }
                    '*' => Quantity { si: x.si * y.si, dim: combine(x.dim, y.dim, 1).ok_or_else(|| at_op("the units grow too high powers".into(), String::new()))? },
                    '/' => {
                        if counts && y.si == 0.0 {
                            return Err(err("division by zero", "the value after / is 0", r.start, r.end));
                        }
                        Quantity { si: x.si / y.si, dim: combine(x.dim, y.dim, -1).ok_or_else(|| at_op("the units grow too high powers".into(), String::new()))? }
                    }
                    _ => power(x, y, counts, &at_op)?,
                }
            }
            Node::Call { name, args } => call(name, args, counts, lookup, values, self)?,
        };
        // (numbers that are known and count never give NaN: what would is refused above)
        if q.si.is_infinite() {
            if !counts {
                return Ok(Quantity { si: f64::NAN, dim: q.dim });
            }
            return Err(here("the result is not a finite number".into(), "look for a huge power or a division by a tiny value".into()));
        }
        Ok(q)
    }

    /// Whether a condition holds; None when that is not known.
    fn condition(&self, counts: bool, lookup: Lookup, values: &[Quantity]) -> Result<Option<bool>, ExprError> {
        let q = self.work_out(counts, lookup, values)?;
        if q.dim != Dim::NONE {
            return Err(err(format!("a condition is a comparison, not {}", describe_dim(q.dim)), "compare it with a value, e.g. z > 2 m", self.start, self.end));
        }
        Ok(holds(q.si))
    }
}

/// A condition as a number: 1 where it holds, 0 where it does not, NaN where that is not known.
fn truth(c: Option<bool>) -> Quantity {
    Quantity { si: c.map_or(f64::NAN, |c| if c { 1.0 } else { 0.0 }), dim: Dim::NONE }
}

/// The condition a number stands for: any but 0 holds, NaN is not known.
fn holds(x: f64) -> Option<bool> {
    (!x.is_nan()).then_some(x != 0.0)
}

fn compare(op: char, x: f64, y: f64) -> bool {
    match op {
        '<' => x < y,
        '≤' => x <= y,
        '>' => x > y,
        '≥' => x >= y,
        '=' => x == y,
        _ => x != y,
    }
}

fn mismatch_hint(x: Quantity, y: Quantity) -> String {
    let (plain, other) = match (x.dim == Dim::NONE, y.dim == Dim::NONE) {
        (true, false) => (x, y),
        (false, true) => (y, x),
        _ => return "both sides of + and - need the same kind of unit".into(),
    };
    if other.dim == Dim::ANGLE {
        format!("give the number a unit: {} rad or {} deg", show(plain.si), show(plain.si.to_degrees()))
    } else {
        format!("give the number a unit, e.g. {} {}", show(plain.si), unit_of(other.dim))
    }
}

fn power(x: Quantity, y: Quantity, counts: bool, at: &dyn Fn(String, String) -> ExprError) -> Result<Quantity, ExprError> {
    if y.dim != Dim::NONE {
        return Err(at(format!("a power must be a plain number, not {}", describe_dim(y.dim)), String::new()));
    }
    if x.dim == Dim::NONE {
        if counts && x.si < 0.0 && y.si.fract() != 0.0 {
            return Err(at(format!("a negative number ({}) to the power {} is not defined", show(x.si), show(y.si)), String::new()));
        }
        return Ok(Quantity { si: x.si.powf(y.si), dim: Dim::NONE });
    }
    let n = y.si.round();
    if y.si.is_nan() || (y.si - n).abs() > 1e-9 || n.abs() > 64.0 {
        // a power that changes from place to place, or is no whole number, needs a ratio
        let to = if y.si.is_nan() { "one that changes".to_string() } else { show(y.si) };
        return Err(at(format!("{} can only be raised to a whole power, not {to}", describe_dim(x.dim)), format!("divide it by a value of its kind first, e.g. (z / 10 {})^0.16; sqrt(x) is the square root", unit_of(x.dim))));
    }
    let n = n as i32;
    let d = Dim::NONE.times(x.dim, n).ok_or_else(|| at("the units grow too high powers".into(), String::new()))?;
    Ok(Quantity { si: x.si.powi(n), dim: d })
}

fn call(name: &str, args: &[Expr], counts: bool, lookup: Lookup, values: &[Quantity], whole: &Expr) -> Result<Quantity, ExprError> {
    let v: Vec<Quantity> = args.iter().map(|a| a.work_out(counts, lookup, values)).collect::<Result<_, _>>()?;
    let at = |i: usize, m: String, h: &str| err(m, h, args[i].start, args[i].end);
    let plain = |si: f64| Quantity { si, dim: Dim::NONE };
    let angle = |si: f64| Quantity { si, dim: Dim::ANGLE };
    let need_plain = |i: usize| -> Result<f64, ExprError> {
        if v[i].dim == Dim::NONE {
            Ok(v[i].si)
        } else {
            Err(at(i, format!("{name} needs a plain number, not {}", describe_dim(v[i].dim)), ""))
        }
    };
    let same = |i: usize| -> Result<(), ExprError> {
        if v[i].dim == v[0].dim {
            Ok(())
        } else {
            Err(at(i, format!("the values of {name} need the same kind of unit: {} and {}", describe_dim(v[0].dim), describe_dim(v[i].dim)), ""))
        }
    };
    Ok(match name {
        "sin" | "cos" | "tan" => {
            if v[0].dim != Dim::NONE && v[0].dim != Dim::ANGLE {
                return Err(at(0, format!("{name} needs an angle or a plain number, not {}", describe_dim(v[0].dim)), ""));
            }
            let x = v[0].si;
            plain(match name {
                "sin" => x.sin(),
                "cos" => x.cos(),
                _ => x.tan(),
            })
        }
        "asin" | "acos" => {
            let x = need_plain(0)?;
            if counts && !x.is_nan() && !(-1.0..=1.0).contains(&x) {
                return Err(at(0, format!("{name} needs a value from -1 to 1, not {}", show(x)), ""));
            }
            angle(if name == "asin" { x.asin() } else { x.acos() })
        }
        "atan" => angle(need_plain(0)?.atan()),
        "atan2" => {
            same(1)?;
            angle(v[0].si.atan2(v[1].si))
        }
        "sqrt" => {
            if counts && v[0].si < 0.0 {
                return Err(at(0, format!("the square root of a negative number ({})", show(v[0].si)), ""));
            }
            if v[0].dim.0.iter().any(|e| e % 2 != 0) {
                return Err(at(0, format!("the square root of {} has no unit", describe_dim(v[0].dim)), ""));
            }
            let d = v[0].dim.0.map(|e| e / 2);
            Quantity { si: v[0].si.sqrt(), dim: Dim(d) }
        }
        "exp" => plain(need_plain(0)?.exp()),
        "ln" | "log10" => {
            let x = need_plain(0)?;
            if counts && x <= 0.0 {
                return Err(at(0, format!("{name} needs a value above 0, not {}", show(x)), ""));
            }
            plain(if name == "ln" { x.ln() } else { x.log10() })
        }
        "abs" => Quantity { si: v[0].si.abs(), dim: v[0].dim },
        "floor" => Quantity { si: v[0].si.floor(), dim: v[0].dim },
        "ceil" => Quantity { si: v[0].si.ceil(), dim: v[0].dim },
        "round" => Quantity { si: v[0].si.round(), dim: v[0].dim },
        "min" | "max" => {
            for i in 1..v.len() {
                same(i)?;
            }
            let pick = |a: f64, b: f64| if a.is_nan() || b.is_nan() { f64::NAN } else if name == "min" { a.min(b) } else { a.max(b) };
            Quantity { si: v.iter().map(|q| q.si).reduce(pick).unwrap_or(0.0), dim: v[0].dim }
        }
        "pow" => power(v[0], v[1], counts, &|m, h| err(m, h, whole.start, whole.end))?,
        _ => unreachable!("every function is evaluated"),
    })
}

// ---------------------------------------------------------------- references

/// Every reference in `text`, in which `variables` are no parameters, with where it is and how it is
/// written; best effort when the expression does not parse.
fn refs_at(text: &str, variables: &[&str]) -> Vec<(String, usize, usize, Style)> {
    if let Ok(e) = parse_in(text, variables) {
        let mut v = vec![];
        e.refs(&mut v);
        return v;
    }
    let p = Parser { s: text.chars().collect(), pos: 0, depth: 0, variables };
    let (mut i, mut after_num, mut out) = (0, false, vec![]);
    while i < p.s.len() {
        if p.s[i].is_whitespace() {
            i += 1;
            continue;
        }
        match p.lex(i) {
            Ok((Tok::Ref(n, st), e)) => {
                out.push((n, i, e, st));
                (after_num, i) = (false, e);
            }
            Ok((Tok::Word(w), e)) => {
                let call = p.s.get(p.ws(e)) == Some(&'(');
                if !after_num && !call && !is_reserved(&w) && !variables.contains(&w.as_str()) {
                    out.push((w, i, e, Style::Bare));
                }
                (after_num, i) = (false, e);
            }
            Ok((Tok::Num(_), e)) => (after_num, i) = (true, e),
            Ok((Tok::End, _)) => break,
            Ok((_, e)) => (after_num, i) = (false, e),
            Err(_) => i += 1,
        }
    }
    out
}

/// The parameters an expression uses, each once, in order.
pub fn references(text: &str) -> Vec<String> {
    references_in(text, &[])
}

/// [`references`] of an expression read with `variables` ([`parse_in`]).
pub fn references_in(text: &str, variables: &[&str]) -> Vec<String> {
    let mut v: Vec<String> = vec![];
    for (n, ..) in refs_at(text, variables) {
        if !v.contains(&n) {
            v.push(n);
        }
    }
    v
}

/// Every name an expression uses with where it is written (characters `start..end`), in order:
/// for placing a problem with one of them (an expression report's unknown report).
pub fn reference_spans(text: &str) -> Vec<(String, usize, usize)> {
    refs_at(text, &[]).into_iter().map(|(n, a, b, _)| (n, a, b)).collect()
}

/// `text` with its references to parameter `old` naming `new` instead, written as they were
/// (`${…}`, `$…` or bare) where `new` allows it.
pub fn rename_reference(text: &str, old: &str, new: &str) -> String {
    rename_reference_in(text, old, new, &[])
}

/// [`rename_reference`] in an expression read with `variables` ([`parse_in`]): a new name that is
/// one of them is written `${…}`.
pub fn rename_reference_in(text: &str, old: &str, new: &str, variables: &[&str]) -> String {
    let chars: Vec<char> = text.chars().collect();
    let mut out = String::with_capacity(text.len());
    let mut last = 0;
    for (_, a, b, style) in refs_at(text, variables).into_iter().filter(|r| r.0 == old) {
        out.extend(&chars[last..a]);
        out.push_str(&match style {
            Style::Dollar if is_word(new) => format!("${new}"),
            Style::Bare if is_word(new) && !is_reserved(new) && !variables.contains(&new) => new.to_string(),
            _ => reference(new),
        });
        last = b;
    }
    out.extend(&chars[last..]);
    out
}

/// The name in `names` closest to `name` (a different case, a typo or two), if one is close.
pub fn closest<'a>(name: &str, names: impl Iterator<Item = &'a str>) -> Option<&'a str> {
    let low = name.to_lowercase();
    let mut best: Option<(usize, &str)> = None;
    for n in names {
        let d = distance(&low, &n.to_lowercase());
        let limit = (name.chars().count().max(n.chars().count()) / 3).max(1);
        if d <= limit && best.is_none_or(|(bd, _)| d < bd) {
            best = Some((d, n));
        }
    }
    best.map(|(_, n)| n)
}

/// How many letters to change, add, leave out or swap with the one beside it to make `b` of `a`.
fn distance(a: &str, b: &str) -> usize {
    let (a, b): (Vec<char>, Vec<char>) = (a.chars().collect(), b.chars().collect());
    let mut before = vec![];
    let mut last: Vec<usize> = (0..=b.len()).collect();
    for i in 1..=a.len() {
        let mut row = vec![i; b.len() + 1];
        for j in 1..=b.len() {
            row[j] = (last[j] + 1).min(row[j - 1] + 1).min(last[j - 1] + usize::from(a[i - 1] != b[j - 1]));
            if i > 1 && j > 1 && a[i - 1] == b[j - 2] && a[i - 2] == b[j - 1] {
                row[j] = row[j].min(before[j - 2] + 1);
            }
        }
        before = std::mem::replace(&mut last, row);
    }
    last[b.len()]
}

// ---------------------------------------------------------------- all parameters

/// What kind of problem a parameter or an expression has, for the issue's rule.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Problem {
    /// Does not parse, or the arithmetic does not work out (units, a function's domain).
    Invalid,
    /// Names a parameter that does not exist.
    Unknown,
    /// Parameters that need each other.
    Cycle,
    /// Uses a parameter that has a problem itself.
    Depends,
}

impl Problem {
    pub fn id(self) -> &'static str {
        match self {
            Problem::Invalid => "invalid",
            Problem::Unknown => "unknown",
            Problem::Cycle => "cycle",
            Problem::Depends => "depends",
        }
    }
}

/// Why a parameter or an expression has no value.
#[derive(Clone, Debug, PartialEq)]
pub struct ParamError {
    pub problem: Problem,
    pub message: String,
    pub hint: String,
    /// The expression with a misspelt name put right, when one parameter's name is close.
    pub fixed: Option<String>,
    /// Characters `start..end` of the expression the problem is about.
    pub start: usize,
    pub end: usize,
}

impl fmt::Display for ParamError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{}", self.message)?;
        if !self.hint.is_empty() {
            write!(f, "; {}", self.hint)?;
        }
        Ok(())
    }
}

impl ParamError {
    fn invalid(e: ExprError) -> ParamError {
        ParamError { problem: Problem::Invalid, message: e.message, hint: e.hint, fixed: None, start: e.start, end: e.end }
    }
}

/// The values of a case's parameters, evaluated in dependency order.
#[derive(Clone, Debug, Default)]
pub struct Values {
    names: Vec<String>,
    values: HashMap<String, Result<Quantity, ParamError>>,
}

struct Walk<'a> {
    params: &'a [Parameter],
    parsed: HashMap<&'a str, Result<Expr, ExprError>>,
    state: HashMap<&'a str, bool>,
    stack: Vec<&'a str>,
    out: HashMap<String, Result<Quantity, ParamError>>,
}

impl<'a> Walk<'a> {
    fn known(&self, name: &str) -> Option<&'a str> {
        self.params.iter().find(|p| p.name == name).map(|p| p.name.as_str())
    }

    fn visit(&mut self, name: &'a str) {
        if self.state.contains_key(name) {
            return;
        }
        self.state.insert(name, false);
        self.stack.push(name);
        let mut refs = vec![];
        if let Some(Ok(e)) = self.parsed.get(name) {
            e.refs(&mut refs);
        }
        for (r, ..) in refs {
            let Some(r) = self.known(&r) else { continue };
            match self.state.get(r) {
                Some(false) => {
                    // a loop: from r's place on the stack to here, and back to r
                    let i = self.stack.iter().position(|x| *x == r).unwrap_or(0);
                    let members: Vec<&'a str> = self.stack[i..].to_vec();
                    let (message, hint) = if members.len() == 1 {
                        (format!("{} uses itself", reference(r)), "give it a value that does not need it".to_string())
                    } else {
                        // "a loop: A uses B, which uses A", in words a plain font shows everywhere
                        let mut chain = format!("{} uses {}", members[0], members.get(1).unwrap_or(&r));
                        for m in members.iter().skip(2).chain(std::iter::once(&r)) {
                            chain.push_str(&format!(", which uses {m}"));
                        }
                        (format!("a loop: {chain}"), "change one of them so it does not use the next".to_string())
                    };
                    for m in members {
                        let len = self.params.iter().find(|p| p.name == m).map_or(0, |p| p.expression.chars().count());
                        let e = ParamError { problem: Problem::Cycle, message: message.clone(), hint: hint.clone(), fixed: None, start: 0, end: len };
                        self.out.entry(m.to_string()).or_insert(Err(e));
                    }
                }
                Some(true) => {}
                None => self.visit(r),
            }
        }
        self.stack.pop();
        if !self.out.contains_key(name) {
            let p = self.params.iter().find(|p| p.name == name).expect("a parameter");
            let r = match &self.parsed[name] {
                Ok(e) => check(&p.expression, e, self.params.iter().map(|p| p.name.as_str()), &|n| self.out.get(n).cloned(), &[]),
                Err(e) => Err(ParamError::invalid(e.clone())),
            };
            self.out.insert(name.to_string(), r);
        }
        self.state.insert(name, true);
    }
}

/// The value of parsed expression `e` (the text `text`), with `value` giving each parameter's
/// (`None`: no such parameter) and `names` all of them, for suggestions.
fn check<'a>(text: &str, e: &Expr, names: impl Iterator<Item = &'a str> + Clone, value: &dyn Fn(&str) -> Option<Result<Quantity, ParamError>>, variables: &[(&str, Quantity)]) -> Result<Quantity, ParamError> {
    let mut refs = vec![];
    e.refs(&mut refs);
    for (r, a, b, _) in &refs {
        if value(r).is_none() {
            let near = closest(r, names.clone());
            let all: Vec<&str> = names.clone().collect();
            let hint = match near {
                _ if !variables.is_empty() && all.is_empty() => format!("a function takes {}, and the case's parameters as ${{Name}}", variables.iter().map(|v| v.0).collect::<Vec<_>>().join(", ")),
                Some(n) => format!("did you mean {}?", reference(n)),
                None if all.is_empty() => "add it as a parameter first".to_string(),
                None => format!("add it as a parameter first; the parameters are {}", all.join(", ")),
            };
            return Err(ParamError {
                problem: Problem::Unknown,
                message: format!("there is no parameter \"{r}\""),
                hint,
                fixed: near.map(|n| rename_reference(text, r, n)),
                start: *a,
                end: *b,
            });
        }
    }
    for (r, a, b, _) in &refs {
        if let Some(Err(e)) = value(r) {
            return Err(ParamError {
                problem: Problem::Depends,
                message: format!("it uses {}, which has a problem: {}", reference(r), e.message),
                hint: format!("put {} right first", reference(r)),
                fixed: None,
                start: *a,
                end: *b,
            });
        }
    }
    let known: Vec<Quantity> = variables.iter().map(|v| v.1).collect();
    let lookup = |n: &str| match value(n) {
        Some(Ok(q)) => Ok(q),
        _ => Err((format!("{} has no value", reference(n)), String::new())),
    };
    e.eval_in(&lookup, &known).map_err(ParamError::invalid)
}

impl Values {
    /// Evaluate `params` in dependency order: a parameter that uses others comes after them, a
    /// loop is named, and one with a problem passes it on to those that use it.
    pub fn of(params: &[Parameter]) -> Values {
        let parsed = params.iter().map(|p| (p.name.as_str(), parse(&p.expression))).collect();
        let mut w = Walk { params, parsed, state: HashMap::new(), stack: vec![], out: HashMap::new() };
        for p in params {
            w.visit(&p.name);
        }
        Values { names: params.iter().map(|p| p.name.clone()).collect(), values: w.out }
    }

    /// Parameter `name`'s value, or why it has none; `None` when there is no such parameter.
    pub fn get(&self, name: &str) -> Option<&Result<Quantity, ParamError>> {
        self.values.get(name)
    }

    pub fn names(&self) -> impl Iterator<Item = &str> + Clone {
        self.names.iter().map(String::as_str)
    }

    /// The value of an expression over these parameters (a binding's, or text being typed).
    pub fn eval(&self, text: &str) -> Result<Quantity, ParamError> {
        let e = parse(text).map_err(ParamError::invalid)?;
        check(text, &e, self.names(), &|n| self.values.get(n).cloned(), &[])
    }

    /// An expression over these parameters and `variables`, each a name and a value (NaN: it changes),
    /// as arithmetic on the variables' values in SI units, with the kind of what it gives.
    pub fn function(&self, text: &str, variables: &[(&str, Quantity)]) -> Result<(Fast, Quantity), ParamError> {
        let names: Vec<&str> = variables.iter().map(|v| v.0).collect();
        let e = parse_in(text, &names).map_err(ParamError::invalid)?;
        let q = check(text, &e, self.names(), &|n| self.values.get(n).cloned(), variables)?;
        let known: Vec<f64> = variables.iter().map(|v| v.1.si).collect();
        Ok((e.fast(&|n| self.values.get(n).and_then(|v| v.as_ref().ok()).map_or(f64::NAN, |q| q.si), &known), q))
    }
}

// ---------------------------------------------------------------- the numbers bindings write

/// The JSON object of a setup tree node such as `bodies/Lifeboat/launch` or `regions/Sea/Hull`
/// in the setup's JSON form.
pub fn setup_node_mut<'a>(setup: &'a mut Value, node: &str) -> Result<&'a mut Value, String> {
    let mut seg = node.split('/').filter(|s| !s.is_empty());
    let folder = seg.next().ok_or("give a node, e.g. bodies/Lifeboat/launch")?;
    let key =
        setup_folder(folder).ok_or_else(|| format!("\"{folder}\" is not a setup folder (materials, geometry, physics, regions, solids, bodies, panels, frames, acoustics)"))?;
    // far-field noise is one object, its sources and receivers lists of named ones
    let cur = if key == "acoustics" {
        setup.get_mut(key).filter(|v| v.is_object()).ok_or("the case has no far-field noise")?
    } else {
        let name = seg.next().ok_or_else(|| format!("give the object's name after {folder}/"))?;
        let list = setup.get_mut(key).ok_or("no such folder")?;
        named(list, name).ok_or_else(|| format!("no object \"{name}\" in {folder}"))?
    };
    let rest: Vec<&str> = seg.collect();
    descend(cur, &rest, node)
}

/// The setup's key of a tree folder.
pub fn setup_folder(f: &str) -> Option<&'static str> {
    Some(match f {
        "materials" => "materials",
        "geometry" => "parts",
        "physics" => "physics",
        "regions" => "regions",
        "solids" => "solids",
        "bodies" => "bodies",
        "panels" => "panels",
        "frames" => "frames",
        "acoustics" => "acoustics",
        _ => return None,
    })
}

/// The object called `name` in a JSON list of named objects.
pub fn named<'a>(list: &'a mut Value, name: &str) -> Option<&'a mut Value> {
    list.as_array_mut()?.iter_mut().find(|o| o.get("name").and_then(Value::as_str) == Some(name))
}

/// Go down from `cur` along tree path segments: a key, an object of a list by its name, or a
/// boundary by its name.
pub fn descend<'a>(mut cur: &'a mut Value, segments: &[&str], node: &str) -> Result<&'a mut Value, String> {
    for s in segments {
        cur = if cur.get(*s).is_some() {
            cur.get_mut(*s).unwrap()
        } else if cur.is_array() {
            // a list of named objects (far-field noise's sources and receivers)
            named(cur, s).ok_or_else(|| format!("nothing called \"{s}\" under {node}"))?
        } else if let Some(b) = cur.get_mut("boundaries") {
            named(b, s).ok_or_else(|| format!("nothing called \"{s}\" under {node}"))?
        } else {
            return Err(format!("nothing called \"{s}\" under {node}"));
        };
    }
    Ok(cur)
}

fn is_resolved(v: &Value) -> bool {
    v.get("value").is_some() && v.get("source").and_then(|s| s.get("kind")).is_some() && v.get("locked").is_some()
}

/// The value at dotted field path `field` (`speed`, `direction.0`, `initial.velocity.2`) of
/// node object `obj`; `node` names it in errors, which list the numbers the node has.
pub fn field_ref<'a>(obj: &'a Value, field: &str, node: &str) -> Result<&'a Value, String> {
    let missing = |what: String| {
        let all = number_fields(obj);
        let have = if all.is_empty() { String::new() } else { format!("; its numbers are {}", all.join(", ")) };
        format!("{node} has no {what}{have}")
    };
    let mut cur = obj;
    let mut path = String::new();
    for s in field.split('.') {
        if !path.is_empty() {
            path.push('.');
        }
        path.push_str(s);
        cur = match cur {
            Value::Array(a) => {
                let n = a.len();
                let i: usize = s.parse().map_err(|_| missing(format!("\"{path}\" (give a component 0 to {})", n.saturating_sub(1))))?;
                a.get(i).ok_or_else(|| missing(format!("\"{path}\" (it has {n} components)")))?
            }
            Value::Object(m) => match m.get(s) {
                Some(Value::Null) => return Err(format!("{node} has no \"{path}\": it is not set")),
                Some(v) => v,
                None => return Err(missing(format!("\"{path}\""))),
            },
            _ => return Err(missing(format!("\"{path}\""))),
        };
    }
    Ok(cur)
}

/// [`field_ref`], to change the value.
pub fn field_mut<'a>(obj: &'a mut Value, field: &str, node: &str) -> Result<&'a mut Value, String> {
    field_ref(obj, field, node)?;
    let mut cur = obj;
    for s in field.split('.') {
        cur = match cur {
            Value::Array(a) => &mut a[s.parse::<usize>().expect("checked")],
            other => other.get_mut(s).expect("checked"),
        };
    }
    Ok(cur)
}

/// The number a field holds: a plain number, or a `Resolved` one's value.
pub fn number_of(v: &Value) -> Option<f64> {
    if is_resolved(v) {
        v["value"].as_f64()
    } else {
        v.as_f64()
    }
}

/// Write `si` into field `v`: a number (whole-number fields get a whole number), or a
/// `Resolved` one, which becomes your value and locked. Returns whether it changed.
pub fn write_number(v: &mut Value, si: f64) -> Result<bool, String> {
    if !si.is_finite() {
        return Err("the value is not a finite number".into());
    }
    let new = |old: &Value| -> Result<Value, String> {
        if old.is_u64() {
            if si < -0.5 {
                return Err(format!("needs a whole number of 0 or more, not {}", show(si)));
            }
            Ok(json!(si.round().max(0.0) as u64))
        } else if old.is_i64() {
            Ok(json!(si.round() as i64))
        } else if old.is_number() {
            Ok(json!(si))
        } else {
            Err(match old {
                Value::Array(a) => format!("is a list of {} values: bind each one (field.0, field.1, …)", a.len()),
                Value::String(_) => "is a choice, not a number".into(),
                Value::Bool(_) => "is on or off, not a number".into(),
                _ => "is not a number".into(),
            })
        }
    };
    if is_resolved(v) {
        let n = new(&v["value"])?;
        let changed = v["value"] != n || v["source"]["kind"] != "user" || v["locked"] != true;
        if changed {
            v["value"] = n;
            keep(v);
        }
        return Ok(changed);
    }
    let n = new(v)?;
    let changed = *v != n;
    *v = n;
    Ok(changed)
}

/// Make the automatic value `v` yours as it is, and locked. Anything else stays.
pub fn keep(v: &mut Value) {
    if is_resolved(v) {
        v["source"] = json!({"kind": "user"});
        v["locked"] = json!(true);
    }
}

/// The numbers of a node object, as dotted field paths: what a binding can follow.
pub fn number_fields(obj: &Value) -> Vec<String> {
    fn go(v: &Value, path: &str, depth: usize, out: &mut Vec<String>) {
        let at = |k: &str| if path.is_empty() { k.to_string() } else { format!("{path}.{k}") };
        let Value::Object(m) = v else { return };
        for (k, x) in m {
            if matches!(k.as_str(), "provenance" | "source" | "name" | "boundaries" | "surfaces") {
                continue;
            }
            match x {
                Value::Number(_) => out.push(at(k)),
                _ if is_resolved(x) && x["value"].is_number() => out.push(at(k)),
                Value::Array(a) if !a.is_empty() && a.len() <= 4 && a.iter().all(Value::is_number) => (0..a.len()).for_each(|i| out.push(format!("{}.{i}", at(k)))),
                Value::Object(_) if depth < 2 => go(x, &at(k), depth + 1, out),
                _ => {}
            }
        }
    }
    let mut v = vec![];
    go(obj, "", 0, &mut v);
    v
}

/// The dimension of field `field` of tree node `node`, when it is known: a binding's value must
/// have it (a plain number is taken in SI units).
pub fn field_dim(node: &str, field: &str) -> Option<Dim> {
    let folder = node.split('/').find(|s| !s.is_empty()).unwrap_or("");
    let key = field.split('.').rfind(|s| s.parse::<usize>().is_err()).unwrap_or(field);
    // a wind tunnel's part: where it is, how it is turned (radians, as every angle bound), its scale
    if node.trim_matches('/').starts_with("geometry/parts/") {
        return match key {
            "translate" => Some(Dim::LENGTH),
            "rotate" => Some(Dim::ANGLE),
            "scale" => Some(Dim::NONE),
            _ => None,
        };
    }
    // a component of a list ("min.0" of a box) or a number of its own ("min" of a threshold)
    let listed = field.rsplit('.').next().is_some_and(|s| s.parse::<usize>().is_ok());
    Some(match (folder, key) {
        // derived parts: where they lie and how large they are; a field's value is in the
        // field's own unit
        ("derived_parts", "origin" | "centre" | "from" | "to" | "at" | "u" | "v" | "radius") => Dim::LENGTH,
        ("derived_parts", "min" | "max") if listed => Dim::LENGTH,
        ("derived_parts", "normal" | "resolution" | "points" | "scale" | "count") => Dim::NONE,
        ("derived_parts", _) => return None,
        // an automated mesh's sizes: lengths, or plain numbers (a share of the base size in
        // percent, a growth rate, a y+, a stretching, a count)
        ("meshes", "base_size" | "first_layer" | "metres") => Dim::LENGTH,
        ("meshes", "percent_of_base" | "growth" | "y_plus" | "prism_ratio" | "prism_layers") => Dim::NONE,
        ("materials", "density") => Dim::DENSITY,
        ("materials", "viscosity") => Dim::DYNAMIC_VISCOSITY,
        ("materials", "specific_heat") => Dim::SPECIFIC_HEAT,
        ("materials", "conductivity") => Dim::CONDUCTIVITY,
        ("materials", "expansion") => Dim::EXPANSION,
        // a liquid that does not flow as water does, and one that freezes
        ("materials", "zero_shear" | "infinite_shear" | "plastic_viscosity" | "min_viscosity" | "max_viscosity") => Dim::DYNAMIC_VISCOSITY,
        ("materials", "yield_stress") => Dim::PRESSURE,
        ("materials", "time_constant" | "regularisation") => Dim::TIME,
        ("materials", "liquidus" | "solidus") => Dim::TEMPERATURE,
        ("materials", "solid_density") => Dim::DENSITY,
        ("materials", "solid_specific_heat") => Dim::SPECIFIC_HEAT,
        ("materials", "solid_conductivity") => Dim::CONDUCTIVITY,
        (_, "latent_heat") => Dim::SPECIFIC_ENERGY,
        ("solids", "density") => Dim::DENSITY,
        ("solids", "specific_heat") => Dim::SPECIFIC_HEAT,
        ("solids", "cell_size") => Dim::LENGTH,
        // (of a solid, and of the layer on a thin wall)
        ("solids" | "regions", "conductivity") => Dim::CONDUCTIVITY,
        ("solids" | "regions", "thickness") => Dim::LENGTH,
        ("tunnel", "speed") => Dim::VELOCITY,
        ("tunnel", "nu") => Dim::KINEMATIC_VISCOSITY,
        ("tunnel", "rho") => Dim::DENSITY,
        ("stopping", "seconds" | "window" | "start") => Dim::TIME,
        ("stopping", "passes" | "steps" | "tolerance") => Dim::NONE,
        (_, "speed" | "velocity" | "initial_velocity") => Dim::VELOCITY,
        (_, "direction" | "mach" | "friction" | "intensity" | "viscosity_ratio") => Dim::NONE,
        (_, "pressure" | "initial_pressure" | "total_pressure") => Dim::PRESSURE,
        // an inlet's flow, and what an outlet is to let out
        (_, "volume_flow_rate") => Dim::VOLUME_FLOW,
        (_, "mass_flow_rate" | "mass_flow" | "target_mass_flow") => Dim::MASS_FLOW,
        (_, "temperature" | "initial_temperature" | "reference_temperature" | "saturation_temperature") => Dim::TEMPERATURE,
        ("physics", "evaporation_coefficient" | "condensation_coefficient") => Dim::FREQUENCY,
        (_, "gravity") => Dim::ACCELERATION,
        (_, "time_step" | "dt") => Dim::TIME,
        (_, "mass") => Dim::MASS,
        (_, "cg") => Dim::LENGTH,
        (_, "inertia") => Dim::INERTIA,
        (_, "drag_area") => Dim::AREA,
        (_, "strength") => Dim::FREQUENCY,
        (_, "ramp_angle") => Dim::ANGLE,
        (
            _,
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
            | "reference_length",
        ) => Dim::LENGTH,
        // the wind's profile and the ground under it, a rough wall, and the water that comes in below a level
        ("regions", "reference_height" | "roughness_length" | "ground" | "height" | "water_level") => Dim::LENGTH,
        // plants in the wind: leaf area per volume of crown, and heat taken per volume
        ("regions", "leaf_area_density") => Dim::PER_LENGTH,
        ("regions", "cooling") => Dim::POWER_DENSITY,
        // cavitation: absolute pressures and the reference speed
        (_, "vapour_pressure" | "reference_pressure") => Dim::PRESSURE,
        (_, "reference_speed" | "sound_speed") => Dim::VELOCITY,
        // surface tension: a force per length, N/m
        ("physics", "coefficient" | "surface_tension") => Dim::FORCE_PER_LENGTH,
        ("physics", "diameter" | "depth") => Dim::LENGTH,
        ("physics", "max_time" | "statistics_start" | "min_dt" | "max_dt" | "ramp") => Dim::TIME,
        // far-field noise
        (_, "panel_size") => Dim::LENGTH,
        (_, "speed_of_sound") => Dim::VELOCITY,
        (_, "sample_every") => Dim::NONE,
        _ => return None,
    })
}

/// What a number of `obj` is that the type beside it tells and not its name: the `value` of a wall's `thermal` is a
/// temperature or a heat flux. Its dimension, and what it is called.
pub fn by_type(obj: &Value, field: &str) -> Option<(Dim, &'static str)> {
    let (within, key) = field.rsplit_once('.')?;
    let ty = within.split('.').try_fold(obj, |v, k| v.get(k))?.get("type")?.as_str()?;
    Some(match (ty, key) {
        ("temperature", "value") => (Dim::TEMPERATURE, "temperature"),
        ("heat_flux", "value") => (Dim::HEAT_FLUX, "heat flux"),
        ("convection", "htc" | "coefficient") => (Dim::HEAT_TRANSFER_COEFFICIENT, "heat transfer coefficient"),
        ("convection", "ambient") => (Dim::TEMPERATURE, "ambient temperature"),
        ("total", "value") => (Dim::POWER, "heat made"),
        ("per_volume", "value") => (Dim::POWER_DENSITY, "heat made per volume"),
        _ => return None,
    })
}

/// Does value `q` fit a field of dimension `want`? A plain number fits any field (it is taken
/// in SI units). Err: what to say.
pub fn fits(q: Quantity, want: Option<Dim>) -> Result<(), String> {
    match want {
        Some(d) if q.dim != d && q.dim != Dim::NONE => Err(format!("it is {}, and the field needs {}", describe_dim(q.dim), describe_dim(d))),
        _ => Ok(()),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn val(text: &str) -> Quantity {
        parse(text).unwrap_or_else(|e| panic!("{text}: {e}")).eval(&|n| Err((format!("no {n}"), String::new()))).unwrap_or_else(|e| panic!("{text}: {e}"))
    }

    fn fails(text: &str) -> ExprError {
        match parse(text) {
            Err(e) => e,
            Ok(x) => x.eval(&|n| Err((format!("no {n}"), String::new()))).expect_err(text),
        }
    }

    fn close(a: f64, b: f64) -> bool {
        (a - b).abs() <= 1e-9 * b.abs().max(1.0)
    }

    #[test]
    fn a_name_is_close_when_a_typo_or_two_away() {
        let near = |name: &str| closest(name, ["time", "speed", "direction", "Wind speed"].into_iter());
        // a letter left out, another case, and two letters that changed places
        assert_eq!(
            [near("directon"), near("wind speed"), near("tiem"), near("sepeed"), near("spede")],
            [Some("direction"), Some("Wind speed"), Some("time"), Some("speed"), Some("speed")]
        );
        assert_eq!([near("pressure"), near("mite"), near("")], [None; 3]);
    }

    #[test]
    fn precedence_and_functions() {
        assert!(close(val("1 + 2 * 3").si, 7.0));
        assert!(close(val("(1 + 2) * 3").si, 9.0));
        assert!(close(val("2 ^ 3 ^ 2").si, 512.0), "^ binds from the right");
        assert!(close(val("-2 ^ 2").si, -4.0), "unary minus is weaker than ^");
        assert!(close(val("2 ^ -1").si, 0.5));
        assert!(close(val("8 / 4 / 2").si, 1.0), "/ binds from the left");
        assert!(close(val("2 ** 3").si, 8.0));
        assert!(close(val("max(1, 3, 2) + min(4, 5)").si, 7.0));
        assert!(close(val("atan2(1, 1)").si, std::f64::consts::FRAC_PI_4));
        assert!(close(val("sqrt(16) + abs(-1) + ln(e) + log10(100)").si, 8.0));
        assert!(close(val("2 * pi").si, std::f64::consts::TAU));
        assert!(close(val("pow(2, 10)").si, 1024.0));
        assert!(close(val("ceil(2.1) + floor(2.9) + round(2.5)").si, 8.0));
        assert!(close(val(".5 + 1e3 + 2E-3").si, 1000.502));
        assert!(close(val("2,5").si, 2.5), "a decimal comma outside functions");
        assert!(close(val("max(2,5)").si, 5.0), "inside a function a comma separates values");
    }

    #[test]
    fn units() {
        let u = val("12 m/s");
        assert!(close(u.si, 12.0) && u.dim == Dim::VELOCITY);
        let k = val("60 km/h");
        assert!(close(k.si, 60.0 / 3.6) && k.dim == Dim::VELOCITY);
        let a = val("5 deg");
        assert!(close(a.si, 5f64.to_radians()) && a.dim == Dim::ANGLE);
        assert!(close(val("5°").si, 5f64.to_radians()));
        assert!(close(val("3 in").si, 0.0762));
        assert_eq!(val("9.81 m/s^2").dim, Dim::ACCELERATION);
        assert_eq!(val("9.81 m/s²").dim, Dim::ACCELERATION);
        assert_eq!(val("1025 kg/m3").dim, Dim::DENSITY);
        assert_eq!(val("1.5e-5 m2/s").dim, Dim::KINEMATIC_VISCOSITY);
        assert_eq!(val("2 N·m").dim, Dim::MOMENT);
        assert_eq!(val("2 N · m").dim, Dim::MOMENT);
        assert!(close(val("20 °C").si, 293.15) && val("20 degC").dim == Dim::TEMPERATURE);
        assert!(close(val("5 %").si, 0.05));
        assert!(close(val("12m/s").si, 12.0), "no space before the unit");
        // arithmetic tracks the dimension
        let q = val("0.5 * 1.2 kg/m^3 * (10 m/s)^2");
        assert!(close(q.si, 60.0) && q.dim == Dim::PRESSURE, "{q:?}");
        assert_eq!(val("10 m / 2 s").dim, Dim::VELOCITY, "a number with its unit is one value");
        assert_eq!(val("12 m/s * 2").dim, Dim::VELOCITY);
        assert_eq!(val("sqrt(2 m2)").dim, Dim::LENGTH);
        assert!(close(val("sin(30 deg)").si, 0.5));
        assert!(close(val("cos(0)").si, 1.0));
        assert_eq!(val("atan2(1 m, 1 m)").dim, Dim::ANGLE);
        assert!(close(val("20 °C - 10 °C").si, 10.0), "a difference of temperatures is in K");
        // units Studio shows can be written after a number, brackets and all
        let cp = val("1.005 kJ/(kg·K)");
        assert!(close(cp.si, 1005.0) && cp.dim == Dim::SPECIFIC_HEAT, "{cp:?}");
        assert_eq!(val("0.026 W/(m·K)").dim, Dim::CONDUCTIVITY);
        assert_eq!(val("28.97 g/mol").dim, Dim::MOLAR_MASS);
        assert_eq!(val("2 m⁴").dim, Dim::SECOND_MOMENT);
        assert!(close(val("68 °F").si, 293.15) && close(val("1 atm").si, 101325.0) && close(val("1 cP").si, 1e-3));
        assert!(close(val("2 W/(m·K) * 3 m").si, 6.0), "the bracketed unit ends at its \")\"");
        let mut c = Values::of(&[Parameter::new("L", "2 m")]);
        let q = c.eval("10 m2/(${L} * 2)").unwrap();
        assert!(close(q.si, 2.5) && q.dim == Dim::LENGTH, "brackets that are no unit are a group: {q:?}");
        c = Values::of(&[]);
        assert!(c.eval("1,000").unwrap_err().to_string().contains("type 1000, or 1,0 for 1"), "a thousands comma is refused");
        assert!(close(val("1,0005").si, 1.0005) && close(val("0,125").si, 0.125));
        assert_eq!(unit_of(Dim::SPECIFIC_HEAT), "J/(kg·K)");
        assert_eq!(describe_dim(Dim::MOLAR_MASS), "a molar mass (kg/mol)");
    }

    #[test]
    fn errors_say_where_and_what_to_write() {
        let e = fails("12 m/s + 3 m");
        assert!(e.message.contains("a speed (m/s)") && e.message.contains("a length (m)"), "{e}");
        assert_eq!((e.start, e.end), (7, 8), "at the +");
        let e = fails("5 deg + 0.1");
        assert!(e.hint.contains("0.1 rad") && e.hint.contains("deg"), "{e}");
        let e = fails("2 + 3 m");
        assert!(e.hint.contains("2 m"), "{e}");
        let e = fails("3 furlongs");
        assert!(e.message.contains("\"furlongs\" is not a unit") && e.hint.contains("3 * furlongs"), "{e}");
        let e = fails("5 degrees");
        assert!(e.hint.contains("5 deg"), "{e}");
        let e = fails("2 U_inf");
        assert!(e.hint.contains("2 * U_inf"), "{e}");
        let e = fails("sine(1)");
        assert!(e.hint.contains("sin"), "{e}");
        assert!(fails("log(2)").hint.contains("ln"));
        assert!(fails("sin(3 m)").message.contains("angle"));
        assert!(fails("(1 m/s)^0.5").hint.contains("sqrt"));
        assert!(fails("sqrt(2 m)").message.contains("no unit"));
        assert!(fails("1 / 0").message.contains("division by zero"));
        assert!(fails("asin(2)").message.contains("-1 to 1"));
        assert!(fails("atan2(1)").message.contains("two values"));
        assert!(fails("(1 + 2").message.contains(")"));
        assert!(fails("1 + 2)").message.contains("without its"));
        assert!(fails("").hint.contains("12 m/s"));
        assert!(fails("${U_inf").message.contains("not closed"));
        assert!(fails("U = 3").message.contains("="));
        assert!(fails("2 ^ (1 m)").message.contains("plain number"));
        assert!(fails("1 +").message.contains("missing"));
    }

    #[test]
    fn parameters_in_dependency_order() {
        let p = |n: &str, e: &str| Parameter::new(n, e);
        // defined after the one that uses it, written three ways
        let v = Values::of(&[p("q", "0.5 * rho * $U^2"), p("U", "12 m/s"), p("rho", "1.2 kg/m^3"), p("Re", "${U} * ${L ref} / 1.5e-5 m2/s"), p("L ref", "2 m")]);
        let q = v.get("q").unwrap().as_ref().unwrap();
        assert!(close(q.si, 86.4) && q.dim == Dim::PRESSURE, "{q:?}");
        let re = v.get("Re").unwrap().as_ref().unwrap();
        assert!(close(re.si, 1.6e6) && re.dim == Dim::NONE);
        // a binding's expression over them
        assert!(close(v.eval("2 * U + 1 m/s").unwrap().si, 25.0));
        let e = v.eval("2 * Uu").unwrap_err();
        assert_eq!(e.problem, Problem::Unknown);
        assert_eq!(e.fixed.as_deref(), Some("2 * U"), "the near name, written the same way");
        assert!(e.hint.contains("${U}"), "{e}");
    }

    #[test]
    fn loops_are_named_and_problems_pass_on() {
        let p = |n: &str, e: &str| Parameter::new(n, e);
        let v = Values::of(&[p("A", "${B} + 1"), p("B", "2 * ${C}"), p("C", "${A}"), p("D", "${A} * 2"), p("E", "E + 1"), p("F", "3 m + 2 s"), p("G", "${F}")]);
        for n in ["A", "B", "C"] {
            let e = v.get(n).unwrap().as_ref().unwrap_err();
            assert_eq!(e.problem, Problem::Cycle, "{n}");
            assert!(e.message.contains("a loop: A uses B, which uses C, which uses A"), "{e}");
        }
        assert_eq!(v.get("D").unwrap().as_ref().unwrap_err().problem, Problem::Depends);
        assert!(v.get("E").unwrap().as_ref().unwrap_err().message.contains("uses itself"));
        assert_eq!(v.get("F").unwrap().as_ref().unwrap_err().problem, Problem::Invalid);
        let g = v.get("G").unwrap().as_ref().unwrap_err();
        assert!(g.problem == Problem::Depends && g.message.contains("${F}"), "{g}");
    }

    #[test]
    fn rename_keeps_the_way_references_are_written() {
        assert_eq!(rename_reference("0.5 * ${U} + $U * U - Ux + max(U, 1 m/s)", "U", "U_inf"), "0.5 * ${U_inf} + $U_inf * U_inf - Ux + max(U_inf, 1 m/s)");
        assert_eq!(rename_reference("2 * U + $U", "U", "Inlet speed"), "2 * ${Inlet speed} + ${Inlet speed}");
        assert_eq!(rename_reference("2 m * t + 3 t", "t", "thickness"), "2 m * thickness + 3 t", "a unit is not a reference");
        assert_eq!(rename_reference("2 * U +", "U", "V"), "2 * V +", "an expression that does not parse still follows");
        assert_eq!(references("${a} * b + sin(c) + $a + 2 m"), vec!["a", "b", "c"]);
    }

    #[test]
    fn names_and_fields() {
        assert!(check_name(" U_inf ").is_ok());
        assert!(check_name("Inlet speed").is_ok(), "names with spaces are written ${{Inlet speed}}");
        assert!(check_name("a/b").is_err());
        assert!(check_name("pi").is_err() && check_name("sin").is_err() && check_name("").is_err());
        assert!(is_word("U_inf") && !is_word("2D") && !is_word("Inlet speed"));
        let mut j =
            json!({"name": "Inlet", "type": "inlet", "speed": 10.0, "direction": [1.0, 0.0, 0.0], "steps": 5, "dt": {"value": 0.1, "source": {"kind": "auto"}, "locked": false}});
        assert!(write_number(field_mut(&mut j, "speed", "n").unwrap(), 12.0).unwrap());
        assert!(!write_number(field_mut(&mut j, "speed", "n").unwrap(), 12.0).unwrap(), "unchanged");
        write_number(field_mut(&mut j, "direction.1", "n").unwrap(), 0.5).unwrap();
        write_number(field_mut(&mut j, "steps", "n").unwrap(), 99.6).unwrap();
        write_number(field_mut(&mut j, "dt", "n").unwrap(), 0.2).unwrap();
        assert_eq!(j["speed"], json!(12.0));
        assert_eq!(j["direction"], json!([1.0, 0.5, 0.0]));
        assert_eq!(j["steps"], json!(100), "whole-number fields stay whole");
        assert_eq!(j["dt"], json!({"value": 0.2, "source": {"kind": "user"}, "locked": true}), "a bound automatic value is yours and locked");
        let e = field_mut(&mut j, "pressure", "regions/Tunnel/Inlet").unwrap_err();
        assert!(e.contains("speed") && e.contains("direction.0") && e.contains("dt"), "{e}");
        assert!(field_mut(&mut j, "direction.3", "n").is_err());
        assert!(write_number(field_mut(&mut j, "direction", "n").unwrap(), 1.0).unwrap_err().contains("list of 3"));
        assert!(write_number(&mut json!("overset"), 1.0).is_err());
        assert_eq!(field_dim("regions/Tunnel/Inlet", "speed"), Some(Dim::VELOCITY));
        assert_eq!(field_dim("regions/Tunnel/Inlet", "direction.2"), Some(Dim::NONE));
        assert_eq!(field_dim("physics/Fluid", "initial.velocity.0"), Some(Dim::VELOCITY));
        assert_eq!(field_dim("materials/Air", "viscosity"), Some(Dim::DYNAMIC_VISCOSITY));
        assert_eq!(field_dim("tunnel", "nu"), Some(Dim::KINEMATIC_VISCOSITY));
        assert_eq!(field_dim("stopping/Physical time", "seconds"), Some(Dim::TIME));
        assert!(fits(val("3 m"), Some(Dim::VELOCITY)).unwrap_err().contains("a length (m)"));
        assert!(fits(val("3"), Some(Dim::VELOCITY)).is_ok(), "a plain number is SI");
    }

    /// What a number is goes by where it stands, and by the type beside it where its name says nothing.
    #[test]
    fn a_number_is_what_its_place_and_type_say() {
        assert_eq!(field_dim("solids/Chip", "properties.value.conductivity"), Some(Dim::CONDUCTIVITY));
        assert_eq!(field_dim("regions/Room/Wall", "thin_wall.thickness"), Some(Dim::LENGTH));
        assert_eq!(field_dim("physics/Air", "energy.initial_temperature"), Some(Dim::TEMPERATURE));
        assert_eq!(field_dim("regions/Site/Inlet", "wind.roughness_length"), Some(Dim::LENGTH));
        let solid = json!({"initial_temperature": 293.15, "heat_source": {"type": "total", "value": 20.0},
            "outside": {"type": "convection", "coefficient": 10.0, "ambient": 293.15}});
        assert_eq!(field_dim("solids/Chip", "heat_source.value"), None, "its name says nothing");
        assert_eq!(by_type(&solid, "heat_source.value"), Some((Dim::POWER, "heat made")));
        assert_eq!(by_type(&solid, "outside.coefficient"), Some((Dim::HEAT_TRANSFER_COEFFICIENT, "heat transfer coefficient")));
        assert_eq!(by_type(&solid, "outside.ambient"), Some((Dim::TEMPERATURE, "ambient temperature")));
        assert_eq!((by_type(&solid, "initial_temperature"), by_type(&solid, "outside.type"), by_type(&solid, "nowhere.value")), (None, None, None));
        let wall = |ty: &str| json!({"thermal": {"type": ty, "value": 320.0}});
        assert_eq!(by_type(&wall("temperature"), "thermal.value"), Some((Dim::TEMPERATURE, "temperature")));
        assert_eq!(by_type(&wall("heat_flux"), "thermal.value"), Some((Dim::HEAT_FLUX, "heat flux")));
        // an automatic value made yours is locked; a plain one stays as it is
        let mut v = json!({"value": 1.0, "source": {"kind": "auto", "rule": "r", "reason": "w"}, "locked": false});
        keep(&mut v);
        assert_eq!(v, json!({"value": 1.0, "source": {"kind": "user"}, "locked": true}));
        let mut plain = json!(2.0);
        keep(&mut plain);
        assert_eq!(plain, json!(2.0));
    }

    #[test]
    fn conditions_choose_between_values() {
        assert!(close(val("2 > 1 ? 10 : 20").si, 10.0));
        assert!(close(val("1 > 2 ? 10 : 2 > 1 ? 20 : 30").si, 20.0), "the other value may be a choice again");
        assert!(close(val("1 < 2 && 2 <= 2 || 1 / 0 > 1").si, 1.0), "what decides alone leaves the rest");
        assert!(close(val("1 + 1 == 2").si, 1.0) && close(val("3 != 3").si, 0.0) && close(val("!(3 ≠ 3)").si, 1.0));
        assert!(close(val("!0 + 1").si, 2.0), "! binds as tightly as a minus");
        assert_eq!(val("5 > 3 ? 2 m/s : 7 km/h").dim, Dim::VELOCITY);
        assert!(close(val("0 == 0 ? 0 : 1 / 0").si, 0.0), "the value not chosen may have none");
        assert!(close(val("0 > 1 ? ln(0) + sqrt(-1) + asin(2) / 1 rad + (-1)^0.5 : 3").si, 3.0));
        assert!(close(val("0 > 1 ? (2 > 1 ? 1 / 0 : 1) : 3").si, 3.0), "nor any choice within it");
        assert!(fails("0 < 1 ? 1 / 0 : 2").message.contains("division by zero"));
        assert_eq!(val("0 > 1 ? (2 m)^2 : 3 m2").dim, val("1 m2").dim, "a power's kind goes by its value");
        assert!(close(val("3 m > 0 ? 1 : 2").si, 1.0), "0 is the same in every unit");
        assert!(fails("3 m > 2").hint.contains("2 m"));
        assert!(fails("3 m > 2 s").message.contains("compare a length (m) with a time (s)"));
        assert!(fails("1 > 0 ? 2 m : 3").message.contains("a choice between"));
        assert!(fails("0 > 1 ? 2 m : 3").message.contains("a choice between"), "the kinds are checked of both");
        assert!(fails("3 m ? 1 : 2").message.contains("a condition is a comparison"));
        assert!(fails("0 > 1 && 3 m").message.contains("a condition is a comparison"));
        assert!(fails("1 < 2 < 3").hint.contains("&&"));
        assert!(fails("1 > 0 ? 2").message.contains(":") && fails("1 : 2").message.contains("?"));
        assert!(fails("1 & 2").hint.contains("&&") && fails("2 = 2").hint.contains("=="));
        assert_eq!(references("${a} > b ? c : $d"), vec!["a", "b", "c", "d"]);
    }

    #[test]
    fn functions_of_variables_are_checked_once_and_worked_out_fast() {
        let v = Values::of(&[Parameter::new("U", "12 m/s"), Parameter::new("H", "10 m"), Parameter::new("t", "3 m")]);
        let unknown = |dim: Dim| Quantity { si: f64::NAN, dim };
        let vars = [("z", unknown(Dim::LENGTH)), ("t", unknown(Dim::TIME))];
        let at = |text: &str, z: f64, t: f64| v.function(text, &vars).unwrap_or_else(|e| panic!("{text}: {e}")).0.at(&[z, t]);
        let (f, q) = v.function("U * (z / H)^0.16", &vars).unwrap();
        assert!(q.dim == Dim::VELOCITY && q.si.is_nan(), "{q:?}");
        assert!(close(f.at(&[20.0, 0.0]), 12.0 * 2f64.powf(0.16)) && f.uses(0) && !f.uses(1));
        assert!(close(at("U * (1 + 0.5 * sin(2 * pi * 0.25 Hz * t))", 0.0, 1.0), 18.0), "t is the time, not a tonne");
        assert!(close(at("${t} * 2", 0.0, 9.0), 6.0), "the parameter of the same name");
        assert!(close(at("t < 2 s ? U * t / 2 s : U", 0.0, 0.5), 3.0) && close(at("t < 2 s ? U * t / 2 s : U", 0.0, 5.0), 12.0));
        assert!(close(at("z > 0 && z < H ? min(U, 5 m/s) : 0 * U", 4.0, 0.0), 5.0) && close(at("z > 0 && z < H ? U : 0 * U", 14.0, 0.0), 0.0));
        assert!(at("U * sqrt(z / H)", -1.0, 0.0).is_nan(), "no number there");
        assert!(at("max(U * sqrt(z / H), U)", -1.0, 0.0).is_nan(), "and none hidden by another");
        assert!(close(at("max(z, 2 m)^2 / 1 m2 + 2^-1", 3.0, 0.0), 9.5) && close(at("atan2(z, 1 m) + (ln(e) - abs(-1)) * 1 rad", 1.0, 0.0), std::f64::consts::FRAC_PI_4));
        // what a condition on the parameters alone leaves out is gone
        assert!(!v.function("U > 5 m/s ? U : U * t / 1 s", &vars).unwrap().0.uses(1));
        assert!(!v.function("t > 2 s || U > 5 m/s ? U : U * z / H", &vars).unwrap().0.uses(1), "one side is enough");
        let fails = |text: &str| v.function(text, &vars).unwrap_err();
        assert!(fails("U * z^0.16").hint.contains("(z / 10 m)^0.16"), "{}", fails("U * z^0.16"));
        assert!(fails("U + z").message.contains("a speed (m/s)") && fails("U * (z / H)^t").message.contains("plain number"));
        assert!(fails("5 t").message.contains("\"t\" is not a unit"), "{}", fails("5 t"));
        assert_eq!(fails("Uu * z").problem, Problem::Unknown);
        assert!(v.function("1 / max(z, 0 m)", &vars).is_ok(), "a value not known is no division by zero");
        assert_eq!(references_in("U * z / ${t} + t", &["z", "t"]), vec!["U", "t"]);
        assert_eq!(rename_reference_in("U * z + ${t}", "U", "z", &["z", "t"]), "${z} * z + ${t}", "a name that is a variable keeps its brackets");
    }
}
