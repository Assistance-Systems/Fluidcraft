// SPDX-License-Identifier: AGPL-3.0-or-later
//! Field functions: fields made from others with a formula, like STAR-CCM+'s field functions, e.g.
//! `mag($Velocity) / 10` or `($Pressure - p_ref) / (0.5 * rho_ref * U_ref^2)`.
//!
//! # How to write them
//!
//! | Write | Means |
//! |---|---|
//! | `1`, `0.5`, `1e-3` | numbers |
//! | `$Pressure` | a field: from the solver, a derived field ("Vorticity", ...) or another field function |
//! | `${Pressure coefficient}` | a field whose name has spaces or signs in it |
//! | `$Velocity[0]` | one component of a vector: `[0]` x, `[1]` y, `[2]` z. `$Velocity` alone is the vector, as in `mag($Velocity)` |
//! | `${Velocity gradient}[0][1]` | one component of a tensor, row then column (here ∂u/∂y); `[0]` alone is the first row, a vector |
//! | `+ - * /` | arithmetic. A number times a vector or tensor scales it; a tensor times a vector or a tensor is the matrix product |
//! | `a ^ b` | a to the power b; `2^3^2` is `2^9` and `-2^2` is `-4` |
//! | `< <= > >= == !=` | comparisons: 1 where true, 0 where false |
//! | `&& \|\| !` | and, or, not; any number but 0 counts as true |
//! | `c ? a : b` | a where c is true, b where it is not; e.g. `$Pressure > 0 ? $Pressure : 0` |
//! | `[a, b, c]` | a vector from three numbers (a tensor from three vectors, as its rows) |
//! | `pi`, `e` | 3.14159..., 2.71828... |
//! | `x`, `y`, `z` | the centre of the cell, m, in the global frame |
//! | `r`, `theta` | the radius (m) and angle (rad, −π to π, from +X towards +Y) of the cell centre about the global Z axis |
//! | `radial(v, "Frame")`, `tangential(v, "Frame")`, `axial(v, "Frame")` | the radial, tangential and axial component of the vector `v` about the Z axis of the case's frame called Frame; without the frame, about the global Z axis |
//! | `in_frame(v, "Frame")` | the vector `v` as components in the frame: along its X, Y and Z axes, or (a cylindrical frame) radial, tangential and axial |
//! | `r_in("Frame")`, `theta_in("Frame")` | the radius and the angle of the cell centre about the frame's Z axis (angle 0 along its X axis) |
//! | `t` | the time of the solution, s |
//! | `n` | the step of the solution: the time step of a transient run, the iteration of a steady one |
//! | `rho_ref`, `U_ref`, `p_ref`, `nu_ref`, `L_ref`, `A_ref` | the reference density, speed, pressure, kinematic viscosity, length and area of the case; `p_ref` is the gauge pressure of the undisturbed stream the pressure coefficients are measured from (the free stream's in the density-based solver, else 0) |
//! | `U_inf`, `${U_inf}` | a parameter of the case: its value in SI units, the same in every cell. A field of the same name wins over `$U_inf` and `${U_inf}`, a variable over `U_inf` |
//!
//! Functions ([`FUNCTIONS`] has them for help and completion): `abs sqrt exp ln log10 sin cos tan
//! asin acos atan` and `atan2(y, x) min(a, b, ...) max(a, b, ...) pow(a, b)` on numbers; `mag(v)`
//! (length of a vector), `dot(u, v)`, `cross(u, v)`, `unit(v)`; `grad(f)` (of a number field a
//! vector, of a vector field a tensor); `tr det transpose sym skew` on tensors. Angles are in
//! radians. A value is a number, a vector or a tensor, and an expression is checked before it runs:
//! `$Velocity + 1` or `sqrt($Velocity)` is an error that says where it is and what to write
//! instead. STAR-CCM+'s `$$Velocity` is read as `$Velocity`. Where a value is undefined (outside the
//! flow, `sqrt` of a negative number, a comparison with an undefined value) the result is NaN, drawn
//! grey.
//!
//! The case's parameters come with the field functions ([`parameter`] makes the entries that
//! carry them, [`crate::derived::Evaluator`] reads them); a parameter with a unit gives its unit
//! to the expression (`$Velocity[0] / U_inf` has none, `$Pressure - p_inf` is in Pa).
//!
//! A field function may use other field functions, up to 32 in a row (A uses B, which uses C, ...),
//! but not itself, also not through others: such a loop is an error naming the functions in it.
//! Expressions are parsed once and evaluated a whole zone at a time
//! ([`crate::derived::Evaluator`] does it and keeps the results).
//!
//! # Units
//!
//! A field function's unit is the one written on it. With none written, it is the unit that
//! follows simply from the expression ([`Expression::unit`]): `$Velocity[0]` is in m/s,
//! `grad($Pressure)` in Pa/m, `$Pressure / p_ref` has none. Where a number may convert the unit
//! (`$Pressure / 1000` is in kPa), or units multiply, FluidCraft shows none rather than a wrong one.

use crate::data::{Field, FieldKind, Reference};
use crate::derived::{FieldInfo, Origin};
use fluidcraft_case::scene::FieldFunction;
use fluidcraft_case::setup::Frame;
use rayon::prelude::*;
use std::fmt;
use std::sync::Arc;

/// Cells from which an operation runs in parallel.
const PARALLEL: usize = 1 << 14;
/// Deepest nesting of brackets and signs while parsing, and of operations in the parsed
/// expression; parsing and checking recurse that deep, also on threads with small stacks (rayon's
/// have 2 MiB; the deepest expression and chain take under 1 MiB in a debug build).
const MAX_DEPTH: usize = 32;
const MAX_TREE: usize = 128;
/// Longest chain of field functions that use each other (A uses B, which uses C, ...); evaluating
/// one recurses through all of them (each expression itself is evaluated without recursing).
const MAX_CHAIN: usize = 32;
/// Longest expression, in characters.
const MAX_LEN: usize = 4000;

/// A mistake in an expression, where it is and, when it can, what to write instead.
#[derive(Clone, Debug, PartialEq)]
pub struct ExprError {
    /// What is wrong, e.g. `unknown field "Presure"`.
    pub message: String,
    /// What to write instead, e.g. `did you mean "Pressure"?`.
    pub hint: Option<String>,
    /// The characters `start..end` of the expression it is about (counted in characters, not bytes).
    pub start: usize,
    pub end: usize,
    /// Line and column of `start`, from 1.
    pub line: usize,
    pub column: usize,
}

impl fmt::Display for ExprError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{} at {}:{}", self.message, self.line, self.column)?;
        if let Some(h) = &self.hint {
            write!(f, "; {h}")?;
        }
        Ok(())
    }
}

impl std::error::Error for ExprError {}

fn error(src: &[char], start: usize, end: usize, message: impl Into<String>, hint: Option<String>) -> ExprError {
    let before = &src[..start.min(src.len())];
    let line = before.iter().filter(|c| **c == '\n').count() + 1;
    let column = before.iter().rev().take_while(|c| **c != '\n').count() + 1;
    ExprError { message: message.into(), hint, start, end, line, column }
}

/// A function or variable of field functions, for help and completion.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Help {
    pub name: &'static str,
    pub usage: &'static str,
    pub description: &'static str,
}

const fn h(name: &'static str, usage: &'static str, description: &'static str) -> Help {
    Help { name, usage, description }
}

pub const FUNCTIONS: &[Help] = &[
    h("abs", "abs(a)", "a number without its sign"),
    h("sqrt", "sqrt(a)", "square root"),
    h("exp", "exp(a)", "e to the power a"),
    h("ln", "ln(a)", "natural logarithm"),
    h("log10", "log10(a)", "base-10 logarithm"),
    h("sin", "sin(a)", "sine of an angle in radians"),
    h("cos", "cos(a)", "cosine of an angle in radians"),
    h("tan", "tan(a)", "tangent of an angle in radians"),
    h("asin", "asin(a)", "the angle whose sine is a, radians"),
    h("acos", "acos(a)", "the angle whose cosine is a, radians"),
    h("atan", "atan(a)", "the angle whose tangent is a, radians"),
    h("atan2", "atan2(y, x)", "the angle of the point (x, y) from the x axis, −π to π radians"),
    h("min", "min(a, b, ...)", "the smallest of the numbers"),
    h("max", "max(a, b, ...)", "the largest of the numbers"),
    h("pow", "pow(a, b)", "a to the power b, the same as a ^ b"),
    h("mag", "mag(v)", "the length of a vector (the size of a tensor, of a number without its sign)"),
    h("dot", "dot(u, v)", "dot product of two vectors"),
    h("cross", "cross(u, v)", "cross product of two vectors"),
    h("unit", "unit(v)", "the vector divided by its length"),
    h("grad", "grad(f)", "gradient: of a number field a vector, of a vector field a tensor (row i: the gradient of component i)"),
    h("tr", "tr(T)", "trace of a tensor: the sum of its diagonal"),
    h("det", "det(T)", "determinant of a tensor"),
    h("transpose", "transpose(T)", "the tensor with rows and columns swapped"),
    h("sym", "sym(T)", "symmetric part, ½(T + transpose(T))"),
    h("skew", "skew(T)", "antisymmetric part, ½(T − transpose(T))"),
    h("radial", "radial(v, \"Frame\")", "the component of the vector v away from the Z axis of the frame (without a frame, of the global Z axis)"),
    h("tangential", "tangential(v, \"Frame\")", "the component of the vector v round the Z axis of the frame, towards increasing angle (without a frame, of the global Z axis)"),
    h("axial", "axial(v, \"Frame\")", "the component of the vector v along the Z axis of the frame (without a frame, of the global Z axis)"),
    h("in_frame", "in_frame(v, \"Frame\")", "the vector v as components in the frame: along its X, Y and Z axes, or radial, tangential and axial in a cylindrical frame"),
    h("r_in", "r_in(\"Frame\")", "the radius of the cell centre about the Z axis of the frame, m"),
    h("theta_in", "theta_in(\"Frame\")", "the angle of the cell centre about the Z axis of the frame, rad, from its X axis towards its Y axis"),
];

pub const VARIABLES: &[Help] = &[
    h("x", "x", "x of the cell centre, m, in the global frame"),
    h("y", "y", "y of the cell centre, m, in the global frame"),
    h("z", "z", "z of the cell centre, m, in the global frame"),
    h("r", "r", "radius of the cell centre about the global Z axis, m"),
    h("theta", "theta", "angle of the cell centre about the global Z axis, rad, from +X towards +Y (−π to π)"),
    h("t", "t", "time of the solution, s"),
    h("n", "n", "step of the solution: the time step of a transient run, the iteration of a steady one"),
    h("rho_ref", "rho_ref", "reference density, kg/m³"),
    h("U_ref", "U_ref", "reference speed, m/s"),
    h("p_ref", "p_ref", "reference pressure, Pa, gauge: the free stream's in the density-based solver, 0 in the others; the pressure coefficients are measured from it"),
    h("nu_ref", "nu_ref", "reference kinematic viscosity, m²/s"),
    h("L_ref", "L_ref", "reference length, m"),
    h("A_ref", "A_ref", "reference area, m²"),
    h("pi", "pi", "π = 3.14159..."),
    h("e", "e", "e = 2.71828..."),
];

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Var {
    X,
    Y,
    Z,
    R,
    Theta,
    T,
    N,
    Rho,
    U,
    P,
    Nu,
    L,
    A,
    Pi,
    E,
}

fn var(name: &str) -> Option<Var> {
    use Var::*;
    Some(match name {
        "x" => X,
        "y" => Y,
        "z" => Z,
        "r" => R,
        "theta" => Theta,
        "t" => T,
        "n" => N,
        "rho_ref" => Rho,
        "U_ref" => U,
        "p_ref" => P,
        "nu_ref" => Nu,
        "L_ref" => L,
        "A_ref" => A,
        "pi" => Pi,
        "e" => E,
        _ => return None,
    })
}

/// A parameter of the case as field functions read it: a number in SI units, the same in every
/// cell.
#[derive(Clone, Debug, PartialEq)]
pub struct Parameter {
    pub name: String,
    /// Its value in SI units, or what is wrong with it.
    pub value: Result<f64, String>,
    /// Its SI unit as fields write theirs ("m/s", "kg/m³"), "" for a plain number.
    pub unit: String,
}

/// The parameters of a case travel with its field functions, as entries named with this in front
/// ([`parameter`]); no field's name starts with a NUL.
const PARAMETER: &str = "\0parameter ";

/// Parameter `name`, of value `si` in SI unit `unit` (or what is wrong with it), as an entry of the
/// field functions handed to a [`crate::derived::Evaluator`]: their expressions read it as a number
/// (`U_inf` or `${U_inf}`; a field of the same name wins over `${U_inf}`). It is no field, and no
/// catalog lists it.
pub fn parameter(name: &str, si: Result<f64, String>, unit: &str) -> FieldFunction {
    let expression = match si {
        Ok(v) => format!("{v:?}"),
        Err(e) => format!("!{e}"),
    };
    FieldFunction { name: format!("{PARAMETER}{name}"), expression, unit: unit.to_string() }
}

/// The field functions, and apart from them the parameters that came with them ([`parameter`]).
pub fn split_parameters(functions: &[FieldFunction]) -> (Vec<FieldFunction>, Vec<Parameter>) {
    let mut own = vec![];
    let mut params = vec![];
    for f in functions {
        match f.name.strip_prefix(PARAMETER) {
            Some(name) => {
                let value = match f.expression.strip_prefix('!') {
                    Some(e) => Err(e.to_string()),
                    None => f.expression.parse::<f64>().map_err(|_| format!("\"{}\" is not a number", f.expression)),
                };
                params.push(Parameter { name: name.to_string(), value, unit: f.unit.clone() });
            }
            None => own.push(f.clone()),
        }
    }
    (own, params)
}

/// Whether the expression of `f` reads `g`, another field function (by its name) or a parameter
/// ([`parameter`]).
pub fn reads(f: &FieldFunction, g: &FieldFunction) -> bool {
    match g.name.strip_prefix(PARAMETER) {
        Some(name) => f.expression.split(|c: char| !(c.is_alphanumeric() || c == '_')).any(|word| word == name),
        None => f.references().contains(&g.name),
    }
}

/// The case's frames travel with its field functions too, as entries named with this in front
/// ([`frame`]); expressions refer to them by name in quotes (`radial($Velocity, "Propeller")`).
const FRAME: &str = "\0frame ";

/// Frame `f` as an entry of the field functions handed to a [`crate::derived::Evaluator`]: the
/// expressions of the others may name it. It is no field, and no catalog lists it.
pub fn frame(f: &Frame) -> FieldFunction {
    FieldFunction { name: format!("{FRAME}{}", f.name), expression: serde_json::to_string(f).unwrap_or_default(), unit: String::new() }
}

/// The field functions, and apart from them the frames that came with them ([`frame`]).
pub fn split_frames(functions: &[FieldFunction]) -> (Vec<FieldFunction>, Vec<Frame>) {
    let mut own = vec![];
    let mut frames = vec![];
    for f in functions {
        match f.name.strip_prefix(FRAME) {
            Some(_) => frames.extend(serde_json::from_str::<Frame>(&f.expression).ok()),
            None => own.push(f.clone()),
        }
    }
    (own, frames)
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Func {
    Abs,
    Sqrt,
    Exp,
    Ln,
    Log10,
    Sin,
    Cos,
    Tan,
    Asin,
    Acos,
    Atan,
    Atan2,
    Min,
    Max,
    Pow,
    Mag,
    Dot,
    Cross,
    Unit,
    Grad,
    Tr,
    Det,
    Transpose,
    Sym,
    Skew,
    Radial,
    Tangential,
    Axial,
    InFrame,
    RIn,
    ThetaIn,
}

impl Func {
    /// A function that reads a frame of the case (its last value, written in quotes).
    fn of_frame(self) -> bool {
        matches!(self, Func::Radial | Func::Tangential | Func::Axial | Func::InFrame | Func::RIn | Func::ThetaIn)
    }

    fn from_name(name: &str) -> Option<Func> {
        use Func::*;
        Some(match name {
            "abs" => Abs,
            "sqrt" => Sqrt,
            "exp" => Exp,
            "ln" => Ln,
            "log10" => Log10,
            "sin" => Sin,
            "cos" => Cos,
            "tan" => Tan,
            "asin" => Asin,
            "acos" => Acos,
            "atan" => Atan,
            "atan2" => Atan2,
            "min" => Min,
            "max" => Max,
            "pow" => Pow,
            "mag" => Mag,
            "dot" => Dot,
            "cross" => Cross,
            "unit" => Unit,
            "grad" => Grad,
            "tr" => Tr,
            "det" => Det,
            "transpose" => Transpose,
            "sym" => Sym,
            "skew" => Skew,
            "radial" => Radial,
            "tangential" => Tangential,
            "axial" => Axial,
            "in_frame" => InFrame,
            "r_in" => RIn,
            "theta_in" => ThetaIn,
            _ => return None,
        })
    }

    /// Fewest and most arguments.
    fn arity(self) -> (usize, usize) {
        match self {
            Func::Atan2 | Func::Pow | Func::Dot | Func::Cross => (2, 2),
            Func::Radial | Func::Tangential | Func::Axial | Func::InFrame => (1, 2),
            Func::Min | Func::Max => (2, usize::MAX),
            _ => (1, 1),
        }
    }

    /// A function of numbers that gives a number.
    fn of_numbers(self) -> Option<fn(f64) -> f64> {
        use Func::*;
        Some(match self {
            Abs => f64::abs,
            Sqrt => f64::sqrt,
            Exp => f64::exp,
            Ln => f64::ln,
            Log10 => f64::log10,
            Sin => f64::sin,
            Cos => f64::cos,
            Tan => f64::tan,
            Asin => f64::asin,
            Acos => f64::acos,
            Atan => f64::atan,
            _ => return None,
        })
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Op {
    Add,
    Sub,
    Mul,
    Div,
    Pow,
    Lt,
    Le,
    Gt,
    Ge,
    Eq,
    Ne,
    And,
    Or,
}

impl Op {
    fn symbol(self) -> &'static str {
        use Op::*;
        match self {
            Add => "+",
            Sub => "-",
            Mul => "*",
            Div => "/",
            Pow => "^",
            Lt => "<",
            Le => "<=",
            Gt => ">",
            Ge => ">=",
            Eq => "==",
            Ne => "!=",
            And => "&&",
            Or => "||",
        }
    }
}

// ---------------------------------------------------------------------------------------------
// Tokens

#[derive(Clone, Debug, PartialEq)]
enum Tok {
    Num(f64),
    /// `$Name` or `${Name}`, without the signs.
    Field(String),
    Ident(String),
    /// A name in double quotes: a frame of the case.
    Str(String),
    Sym(&'static str),
    End,
}

#[derive(Clone, Debug)]
struct Token {
    tok: Tok,
    start: usize,
    end: usize,
}

const SYMBOLS: [&str; 21] = ["<=", ">=", "==", "!=", "&&", "||", "+", "-", "*", "/", "^", "(", ")", "[", "]", ",", "?", ":", "<", ">", "!"];

fn word_char(c: char) -> bool {
    c.is_alphanumeric() || c == '_'
}

fn lex(src: &[char]) -> Result<Vec<Token>, ExprError> {
    let mut out = vec![];
    let mut i = 0;
    let digits = |mut i: usize| {
        while i < src.len() && src[i].is_ascii_digit() {
            i += 1;
        }
        i
    };
    while i < src.len() {
        let c = src[i];
        let start = i;
        if c.is_whitespace() {
            i += 1;
        } else if c.is_ascii_digit() || (c == '.' && src.get(i + 1).is_some_and(|d| d.is_ascii_digit())) {
            i = digits(i);
            if src.get(i) == Some(&'.') {
                i = digits(i + 1);
            }
            if matches!(src.get(i), Some('e' | 'E')) {
                let j = if matches!(src.get(i + 1), Some('+' | '-')) { i + 2 } else { i + 1 };
                if src.get(j).is_some_and(|d| d.is_ascii_digit()) {
                    i = digits(j);
                }
            }
            let text: String = src[start..i].iter().collect();
            let v: f64 = text.parse().map_err(|_| error(src, start, i, format!("\"{text}\" is not a number"), None))?;
            out.push(Token { tok: Tok::Num(v), start, end: i });
        } else if c == '$' {
            i += 1;
            if src.get(i) == Some(&'$') {
                i += 1;
            }
            if src.get(i) == Some(&'{') {
                let open = i;
                let Some(close) = src[open + 1..].iter().position(|c| *c == '}').map(|p| open + 1 + p) else {
                    return Err(error(src, start, src.len(), "the ${ is not closed", Some("end the name with }, e.g. ${Pressure coefficient}".into())));
                };
                let name: String = src[open + 1..close].iter().collect();
                if name.trim().is_empty() {
                    return Err(error(src, start, close + 1, "there is no field name between ${ and }", None));
                }
                out.push(Token { tok: Tok::Field(name.trim().to_string()), start: open + 1, end: close });
                i = close + 1;
            } else {
                let s = i;
                while i < src.len() && word_char(src[i]) {
                    i += 1;
                }
                if s == i {
                    return Err(error(
                        src,
                        start,
                        start + 1,
                        "a $ must be followed by a field name",
                        Some("write e.g. $Pressure, or ${Pressure coefficient} for a name with spaces".into()),
                    ));
                }
                out.push(Token { tok: Tok::Field(src[s..i].iter().collect()), start: s, end: i });
            }
        } else if c == '"' {
            let Some(close) = src[i + 1..].iter().position(|c| *c == '"').map(|p| i + 1 + p) else {
                return Err(error(src, start, src.len(), "the \" is not closed", Some("close the frame's name with a second \", e.g. radial($Velocity, \"Propeller\")".into())));
            };
            let name: String = src[i + 1..close].iter().collect();
            out.push(Token { tok: Tok::Str(name.trim().to_string()), start, end: close + 1 });
            i = close + 1;
        } else if c.is_alphabetic() || c == '_' {
            while i < src.len() && word_char(src[i]) {
                i += 1;
            }
            out.push(Token { tok: Tok::Ident(src[start..i].iter().collect()), start, end: i });
        } else {
            let two: String = src[i..(i + 2).min(src.len())].iter().collect();
            if two == "**" {
                return Err(error(src, i, i + 2, "** is not a power here", Some("write powers with ^, e.g. x^2".into())));
            }
            let one = c.to_string();
            let Some(sym) = SYMBOLS.iter().find(|s| **s == two).or_else(|| SYMBOLS.iter().find(|s| **s == one)) else {
                let hint = match c {
                    '=' => Some("compare with =="),
                    '&' => Some("write && for and"),
                    '|' => Some("write || for or"),
                    '{' | '}' => Some("braces go around field names: ${Name with spaces}"),
                    ';' => Some("a field function is one expression; use c ? a : b to choose between values"),
                    _ => None,
                };
                return Err(error(src, i, i + 1, format!("unexpected \"{c}\""), hint.map(String::from)));
            };
            i += sym.len();
            out.push(Token { tok: Tok::Sym(sym), start, end: i });
        }
    }
    out.push(Token { tok: Tok::End, start: src.len(), end: src.len() });
    Ok(out)
}

// ---------------------------------------------------------------------------------------------
// Syntax tree and parser

#[derive(Clone, Debug)]
struct Expr {
    node: Node,
    start: usize,
    end: usize,
}

#[derive(Clone, Debug)]
enum Node {
    Num(f64),
    Field(String),
    Var(Var),
    /// A name that is no variable; reported when checked, with the fields in view.
    Unknown(String),
    /// A parameter of the case, a `$Name` that is no field or a name that is no variable
    /// ([`Expression::with_parameters`]).
    Param(Box<Parameter>),
    /// A frame of the case, where a function takes one ([`Func::of_frame`]); until it is bound
    /// ([`Expression::with_frames`]) its name stands as an [`Node::Unknown`] in quotes.
    Frame(Box<Frame>),
    Index(Box<Expr>, usize),
    /// `-`, `+` or `!`.
    Unary(char, Box<Expr>),
    Binary {
        op: Op,
        at: (usize, usize),
        a: Box<Expr>,
        b: Box<Expr>,
    },
    Cond(Box<Expr>, Box<Expr>, Box<Expr>),
    Call(Func, Vec<Expr>),
    List(Vec<Expr>),
}

struct Parser<'s> {
    src: &'s [char],
    toks: Vec<Token>,
    at: usize,
    depth: usize,
}

impl Parser<'_> {
    fn peek(&self) -> &Token {
        &self.toks[self.at]
    }

    fn next(&mut self) -> Token {
        let t = self.toks[self.at].clone();
        if self.at + 1 < self.toks.len() {
            self.at += 1;
        }
        t
    }

    fn is(&self, s: &str) -> bool {
        matches!(&self.peek().tok, Tok::Sym(x) if *x == s)
    }

    fn eat(&mut self, s: &str) -> Option<Token> {
        self.is(s).then(|| self.next())
    }

    fn err(&self, t: &Token, message: impl Into<String>, hint: Option<String>) -> ExprError {
        error(self.src, t.start, t.end, message, hint)
    }

    fn deeper(&mut self) -> Result<(), ExprError> {
        self.depth += 1;
        if self.depth > MAX_DEPTH {
            let t = self.peek().clone();
            return Err(self.err(&t, "the expression is nested too deeply", None));
        }
        Ok(())
    }

    /// `c ? a : b`, the lowest precedence.
    fn ternary(&mut self) -> Result<Expr, ExprError> {
        self.deeper()?;
        let c = self.level(&[("||", Op::Or)], Self::and)?;
        let e = if let Some(q) = self.eat("?") {
            let a = self.ternary()?;
            if self.eat(":").is_none() {
                let t = self.peek().clone();
                return Err(self.err(&t, "the ? needs a : after its first value", Some(format!("write condition ? value : other value (the ? is at {})", self.place(q.start)))));
            }
            let b = self.ternary()?;
            Expr { start: c.start, end: b.end, node: Node::Cond(Box::new(c), Box::new(a), Box::new(b)) }
        } else {
            c
        };
        self.depth -= 1;
        Ok(e)
    }

    fn place(&self, at: usize) -> String {
        let e = error(self.src, at, at, "", None);
        format!("{}:{}", e.line, e.column)
    }

    /// Left-associative operators `ops` between values of `next`.
    fn level(&mut self, ops: &[(&str, Op)], next: fn(&mut Self) -> Result<Expr, ExprError>) -> Result<Expr, ExprError> {
        let mut a = next(self)?;
        while let Some(&(_, op)) = ops.iter().find(|(s, _)| self.is(s)) {
            let t = self.next();
            let b = next(self)?;
            a = binary(op, &t, a, b);
        }
        Ok(a)
    }

    fn and(&mut self) -> Result<Expr, ExprError> {
        self.level(&[("&&", Op::And)], Self::equality)
    }

    fn equality(&mut self) -> Result<Expr, ExprError> {
        self.level(&[("==", Op::Eq), ("!=", Op::Ne)], Self::comparison)
    }

    fn comparison(&mut self) -> Result<Expr, ExprError> {
        const OPS: [(&str, Op); 4] = [("<", Op::Lt), ("<=", Op::Le), (">", Op::Gt), (">=", Op::Ge)];
        let a = self.sum()?;
        let Some(&(_, op)) = OPS.iter().find(|(s, _)| self.is(s)) else { return Ok(a) };
        let t = self.next();
        let b = self.sum()?;
        if OPS.iter().any(|(s, _)| self.is(s)) {
            let t = self.peek().clone();
            return Err(self.err(&t, "comparisons cannot be chained", Some("write a < x && x < b".into())));
        }
        Ok(binary(op, &t, a, b))
    }

    fn sum(&mut self) -> Result<Expr, ExprError> {
        self.level(&[("+", Op::Add), ("-", Op::Sub)], Self::product)
    }

    fn product(&mut self) -> Result<Expr, ExprError> {
        self.level(&[("*", Op::Mul), ("/", Op::Div)], Self::unary)
    }

    fn unary(&mut self) -> Result<Expr, ExprError> {
        for s in ["-", "+", "!"] {
            if let Some(t) = self.eat(s) {
                self.deeper()?;
                let a = self.unary()?;
                self.depth -= 1;
                let sign = if s == "-" {
                    '-'
                } else if s == "+" {
                    '+'
                } else {
                    '!'
                };
                return Ok(Expr { start: t.start, end: a.end, node: Node::Unary(sign, Box::new(a)) });
            }
        }
        self.power()
    }

    /// `a ^ b`, right-associative and above the signs: `-2^2` is `-(2^2)`, `2^-1` is allowed.
    fn power(&mut self) -> Result<Expr, ExprError> {
        let base = self.postfix()?;
        match self.eat("^") {
            Some(t) => {
                self.deeper()?;
                let exp = self.unary()?;
                self.depth -= 1;
                Ok(binary(Op::Pow, &t, base, exp))
            }
            None => Ok(base),
        }
    }

    /// Components: `a[i]`.
    fn postfix(&mut self) -> Result<Expr, ExprError> {
        let mut e = self.primary()?;
        while self.eat("[").is_some() {
            let t = self.next();
            let i = match t.tok {
                Tok::Num(v) if v.fract() == 0.0 && (0.0..3.0).contains(&v) => v as usize,
                Tok::Num(v) => return Err(self.err(&t, format!("there is no component {v}"), Some("use [0], [1] or [2] for x, y and z".into()))),
                _ => return Err(self.err(&t, "a component is picked with a plain number", Some("use [0], [1] or [2] for x, y and z".into()))),
            };
            let Some(close) = self.eat("]") else {
                let t = self.peek().clone();
                return Err(self.err(&t, "a ] is missing after the component", None));
            };
            e = Expr { start: e.start, end: close.end, node: Node::Index(Box::new(e), i) };
        }
        Ok(e)
    }

    fn primary(&mut self) -> Result<Expr, ExprError> {
        let prev = self.at.checked_sub(1).map(|p| self.toks[p].clone());
        let t = self.next();
        let node = match &t.tok {
            Tok::Num(v) => Node::Num(*v),
            Tok::Field(name) => Node::Field(name.clone()),
            Tok::Str(name) => Node::Unknown(format!("\"{name}\"")),
            Tok::Ident(name) if self.is("(") => return self.call(&t, name.clone()),
            Tok::Ident(name) => var(name).map_or_else(|| Node::Unknown(name.clone()), Node::Var),
            Tok::Sym("(") => {
                let e = self.ternary()?;
                let Some(close) = self.eat(")") else {
                    let at = self.peek().clone();
                    return Err(self.err(&at, format!("the ( at {} is not closed", self.place(t.start)), Some("add a )".into())));
                };
                return Ok(Expr { start: t.start, end: close.end, node: e.node });
            }
            Tok::Sym("[") => {
                let mut items = vec![self.ternary()?];
                while self.eat(",").is_some() {
                    items.push(self.ternary()?);
                }
                let Some(close) = self.eat("]") else {
                    let at = self.peek().clone();
                    return Err(self.err(&at, format!("the [ at {} is not closed", self.place(t.start)), Some("write a vector as [x, y, z]".into())));
                };
                if items.len() != 3 {
                    return Err(error(self.src, t.start, close.end, format!("a vector has 3 components, this one {}", items.len()), Some("write [x, y, z]".into())));
                }
                return Ok(Expr { start: t.start, end: close.end, node: Node::List(items) });
            }
            Tok::End => {
                return Err(match prev {
                    None => self.err(&t, "the expression is empty", Some("write e.g. mag($Velocity) or $Pressure / 1000".into())),
                    Some(p) => self.err(&t, format!("a value is missing after \"{}\"", text(self.src, &p)), None),
                })
            }
            Tok::Sym(s) => return Err(self.err(&t, format!("a value is missing before \"{s}\""), None)),
        };
        Ok(Expr { node, start: t.start, end: t.end })
    }

    fn call(&mut self, name_tok: &Token, name: String) -> Result<Expr, ExprError> {
        let Some(func) = Func::from_name(&name) else {
            let (message, hint) = if name == "log" {
                ("log is ambiguous".to_string(), "write ln for the natural logarithm or log10 for base 10".to_string())
            } else {
                let names: Vec<&str> = FUNCTIONS.iter().map(|f| f.name).collect();
                let hint = match suggest(&name, &names) {
                    Some(s) => format!("did you mean {s}?"),
                    None => format!("the functions are {}", names.join(", ")),
                };
                (format!("unknown function \"{name}\""), hint)
            };
            return Err(self.err(name_tok, message, Some(hint)));
        };
        self.next();
        let mut args = vec![];
        let end = loop {
            if let Some(close) = self.eat(")") {
                break close.end;
            }
            if !args.is_empty() && self.eat(",").is_none() {
                let t = self.peek().clone();
                return Err(self.err(&t, format!("a , or ) is missing in {name}(...)"), None));
            }
            args.push(self.ternary()?);
        };
        let (lo, hi) = func.arity();
        if args.len() < lo || args.len() > hi {
            let usage = FUNCTIONS.iter().find(|f| f.name == name).map_or("", |f| f.usage);
            let wanted = match (lo, hi) {
                (1, 1) => "1 value".to_string(),
                (l, h) if l == h => format!("{l} values"),
                (l, _) => format!("{l} or more values"),
            };
            return Err(error(self.src, name_tok.start, end, format!("{name} takes {wanted}, here {}", args.len()), Some(format!("write {usage}"))));
        }
        if func.of_frame() {
            let named = matches!(args.last().map(|a| &a.node), Some(Node::Unknown(n)) if n.starts_with('"'));
            let only_frame = matches!(func, Func::RIn | Func::ThetaIn);
            let usage = FUNCTIONS.iter().find(|f| f.name == name).map_or("", |f| f.usage);
            if (only_frame || args.len() == 2) && !named {
                let at = args.last().expect("one value at least");
                return Err(error(self.src, at.start, at.end, format!("{name} takes the frame's name in double quotes"), Some(format!("write {usage}"))));
            }
            if args.len() == 1 && !only_frame {
                // no frame: the global axes
                args.push(Expr { start: end, end, node: Node::Frame(Box::new(Frame::lab())) });
            }
        }
        Ok(Expr { start: name_tok.start, end, node: Node::Call(func, args) })
    }

    /// Why the expression cannot go on at the token after a complete value.
    fn trailing(&self) -> ExprError {
        let t = self.peek().clone();
        let prev = &self.toks[self.at.saturating_sub(1)];
        let hint = match (&prev.tok, &t.tok) {
            (Tok::Field(a), Tok::Ident(b)) => Some(format!("a name with spaces goes in braces: ${{{a} {b}}}")),
            (Tok::Ident(f), Tok::Ident(_) | Tok::Num(_) | Tok::Field(_)) if Func::from_name(f).is_some() => Some(format!("a function takes its values in brackets: {f}(...)")),
            (Tok::Num(_) | Tok::Field(_) | Tok::Sym(")"), Tok::Ident(_) | Tok::Num(_) | Tok::Field(_) | Tok::Sym("(") | Tok::Sym("[")) => {
                Some("multiply with *, e.g. 2 * x".into())
            }
            _ => None,
        };
        match &t.tok {
            Tok::Sym(")") => self.err(&t, "this ) has no ( before it", None),
            Tok::Sym(s) => self.err(&t, format!("unexpected \"{s}\""), hint),
            _ => self.err(&t, format!("an operator is missing before \"{}\"", text(self.src, &t)), hint),
        }
    }
}

fn text(src: &[char], t: &Token) -> String {
    src[t.start..t.end].iter().collect()
}

/// How many operations deep the tree is (without recursion: a long chain of `+` is a deep tree).
fn tree_depth(root: &Expr) -> usize {
    let mut deepest = 0;
    let mut stack = vec![(root, 1)];
    while let Some((e, d)) = stack.pop() {
        deepest = deepest.max(d);
        match &e.node {
            Node::Num(_) | Node::Field(_) | Node::Var(_) | Node::Unknown(_) | Node::Param(_) | Node::Frame(_) => {}
            Node::Index(a, _) | Node::Unary(_, a) => stack.push((a, d + 1)),
            Node::Binary { a, b, .. } => stack.extend([(&**a, d + 1), (&**b, d + 1)]),
            Node::Cond(c, a, b) => stack.extend([(&**c, d + 1), (&**a, d + 1), (&**b, d + 1)]),
            Node::Call(_, args) | Node::List(args) => stack.extend(args.iter().map(|a| (a, d + 1))),
        }
    }
    deepest
}

fn binary(op: Op, t: &Token, a: Expr, b: Expr) -> Expr {
    Expr { start: a.start, end: b.end, node: Node::Binary { op, at: (t.start, t.end), a: Box::new(a), b: Box::new(b) } }
}

// ---------------------------------------------------------------------------------------------
// Checking

fn word(k: FieldKind) -> &'static str {
    match k {
        FieldKind::Scalar => "number",
        FieldKind::Vector => "vector",
        FieldKind::Tensor => "tensor",
    }
}

/// How to get a number out of a value of kind `k`.
fn to_number(k: FieldKind) -> Option<String> {
    match k {
        FieldKind::Scalar => None,
        FieldKind::Vector => Some("use mag(...) for the length of a vector or [0], [1], [2] for one component".into()),
        FieldKind::Tensor => Some("use tr(...), det(...), mag(...) or [i][j] for a number from a tensor".into()),
    }
}

/// `$Name`, or `${Name}` when the name has spaces or signs.
pub fn reference(name: &str) -> String {
    if !name.is_empty() && name.chars().all(word_char) {
        format!("${name}")
    } else {
        format!("${{{name}}}")
    }
}

/// What a field name refers to while checking: its kind, or what is wrong (message, hint).
type Lookup<'l> = dyn FnMut(&str) -> Result<FieldKind, (String, Option<String>)> + 'l;

impl Expr {
    fn kind(&self, src: &[char], look: &mut Lookup, names: &[&str]) -> Result<FieldKind, ExprError> {
        // the kinds of the parts first, from the left; this recurses as deep as the expression
        // goes, so it keeps little on the stack and leaves the rest to `kind_of`
        let parts: Vec<FieldKind> = match &self.node {
            Node::Num(_) | Node::Var(_) | Node::Field(_) | Node::Unknown(_) | Node::Param(_) | Node::Frame(_) => vec![],
            Node::Index(a, _) | Node::Unary(_, a) => vec![a.kind(src, look, names)?],
            Node::Binary { a, b, .. } => vec![a.kind(src, look, names)?, b.kind(src, look, names)?],
            Node::Cond(c, a, b) => {
                let kc = c.kind(src, look, names)?;
                if kc != FieldKind::Scalar {
                    return Err(not_a_condition(src, c, kc));
                }
                vec![kc, a.kind(src, look, names)?, b.kind(src, look, names)?]
            }
            Node::Call(_, args) | Node::List(args) => args.iter().map(|a| a.kind(src, look, names)).collect::<Result<_, _>>()?,
        };
        self.kind_of(&parts, src, look, names)
    }

    /// The kind of this operation from the kinds of its parts.
    #[inline(never)]
    fn kind_of(&self, parts: &[FieldKind], src: &[char], look: &mut Lookup, names: &[&str]) -> Result<FieldKind, ExprError> {
        use FieldKind::*;
        let here = |message: String, hint: Option<String>| error(src, self.start, self.end, message, hint);
        Ok(match &self.node {
            Node::Num(_) | Node::Var(_) | Node::Frame(_) => Scalar,
            Node::Unknown(name) if name.starts_with('"') => {
                return Err(here(
                    format!("the case has no frame called {name}"),
                    Some("frames are in the setup tree under Frames; write the name as it is there, in double quotes".into()),
                ))
            }
            Node::Param(p) => match &p.value {
                Ok(_) => Scalar,
                Err(e) => return Err(here(format!("parameter \"{}\" has a mistake: {e}", p.name), Some("put it right under Tools > Parameters".into()))),
            },
            Node::Field(name) => look(name).map_err(|(m, h)| here(m, h))?,
            Node::Unknown(name) => {
                let hint = match suggest(name, names) {
                    Some(f) => format!("fields start with $: {}", reference(f)),
                    None => {
                        let vars: Vec<&str> = VARIABLES.iter().map(|v| v.name).collect();
                        match suggest(name, &vars) {
                            Some(v) => format!("did you mean {v}?"),
                            None => format!("fields start with $ (e.g. $Pressure); the variables are {}; a parameter is written by its name", vars.join(", ")),
                        }
                    }
                };
                return Err(here(format!("unknown name \"{name}\""), Some(hint)));
            }
            Node::Index(_, i) => match parts[0] {
                Vector => Scalar,
                Tensor => Vector,
                Scalar => return Err(here(format!("a number has no component [{i}]"), Some("[0], [1], [2] pick components of vectors".into()))),
            },
            Node::Unary(sign, _) => {
                let k = parts[0];
                if *sign == '!' && k != Scalar {
                    return Err(here(format!("! works on numbers, not on a {}", word(k)), to_number(k)));
                }
                k
            }
            Node::Binary { op, at, .. } => {
                let (ka, kb) = (parts[0], parts[1]);
                let mismatch = |message: String, hint: Option<String>| error(src, at.0, at.1, message, hint);
                match op {
                    Op::Add | Op::Sub if ka == kb => ka,
                    Op::Add | Op::Sub => {
                        let verb = if *op == Op::Add { "add" } else { "subtract" };
                        return Err(mismatch(format!("cannot {verb} a {} and a {}", word(ka), word(kb)), to_number(if ka == Scalar { kb } else { ka })));
                    }
                    Op::Mul => match (ka, kb) {
                        (Scalar, k) | (k, Scalar) => k,
                        (Tensor, Vector) => Vector,
                        (Tensor, Tensor) => Tensor,
                        (Vector, Vector) => {
                            return Err(mismatch(
                                "cannot multiply two vectors with *".into(),
                                Some("use dot(a, b) for the dot product or cross(a, b) for the cross product".into()),
                            ))
                        }
                        _ => return Err(mismatch("cannot multiply a vector by a tensor".into(), Some("write T * v, or transpose(T) * v for the vector times the tensor".into()))),
                    },
                    Op::Div if kb == Scalar => ka,
                    Op::Div => return Err(mismatch(format!("cannot divide by a {}", word(kb)), to_number(kb))),
                    _ if ka == Scalar && kb == Scalar => Scalar,
                    _ => {
                        let k = if ka == Scalar { kb } else { ka };
                        return Err(mismatch(format!("{} works on numbers, not on a {}", op.symbol(), word(k)), to_number(k)));
                    }
                }
            }
            Node::Cond(..) => {
                let (ka, kb) = (parts[1], parts[2]);
                if ka != kb {
                    return Err(here(format!("both sides of the : must be alike, here a {} and a {}", word(ka), word(kb)), None));
                }
                ka
            }
            Node::Call(func, args) => {
                let kinds = parts;
                let name = FUNCTIONS.iter().find(|f| Func::from_name(f.name) == Some(*func)).map_or("", |f| f.name);
                let wrong = |i: usize, wanted: &str, hint: Option<String>| error(src, args[i].start, args[i].end, format!("{name} takes {wanted}, not a {}", word(kinds[i])), hint);
                let all = |k: FieldKind| kinds.iter().position(|x| *x != k);
                match func {
                    Func::RIn | Func::ThetaIn => Scalar,
                    Func::Radial | Func::Tangential | Func::Axial | Func::InFrame => {
                        if kinds[0] != Vector {
                            return Err(wrong(
                                0,
                                "a vector",
                                if kinds[0] == Scalar { Some("make a vector with [a, b, c], or give a vector field such as $Velocity".into()) } else { None },
                            ));
                        }
                        if *func == Func::InFrame {
                            Vector
                        } else {
                            Scalar
                        }
                    }
                    Func::Mag => Scalar,
                    Func::Dot | Func::Cross | Func::Unit => {
                        if let Some(i) = all(Vector) {
                            return Err(wrong(i, "vectors", if kinds[i] == Scalar { Some("make a vector with [a, b, c]".into()) } else { None }));
                        }
                        if *func == Func::Dot {
                            Scalar
                        } else {
                            Vector
                        }
                    }
                    Func::Grad => match kinds[0] {
                        Scalar => Vector,
                        Vector => Tensor,
                        Tensor => return Err(wrong(0, "a number or a vector field", Some("take the gradient of one component, e.g. grad($T[0])".into()))),
                    },
                    Func::Tr | Func::Det | Func::Transpose | Func::Sym | Func::Skew => {
                        if kinds[0] != Tensor {
                            return Err(wrong(0, "a tensor", Some("grad(...) of a vector field is a tensor".into())));
                        }
                        if matches!(func, Func::Tr | Func::Det) {
                            Scalar
                        } else {
                            Tensor
                        }
                    }
                    _ => {
                        if let Some(i) = all(Scalar) {
                            return Err(wrong(i, "numbers", to_number(kinds[i])));
                        }
                        Scalar
                    }
                }
            }
            Node::List(_) => match parts[..] {
                [Scalar, Scalar, Scalar] => Vector,
                [Vector, Vector, Vector] => Tensor,
                _ => return Err(here("the parts of [a, b, c] must all be numbers (a vector) or all vectors (a tensor)".into(), None)),
            },
        })
    }

    /// Parameters in place of the names that are theirs ([`Expression::with_parameters`]); this
    /// recurses as deep as the tree goes, which parsing keeps to [`MAX_TREE`].
    fn bind(&mut self, params: &[Parameter], is_field: &dyn Fn(&str) -> bool) {
        let named = match &self.node {
            Node::Field(name) if !is_field(name) => Some(name),
            Node::Unknown(name) => Some(name),
            _ => None,
        };
        if let Some(p) = named.and_then(|name| params.iter().find(|p| p.name == *name)) {
            self.node = Node::Param(Box::new(p.clone()));
            return;
        }
        match &mut self.node {
            Node::Num(_) | Node::Field(_) | Node::Var(_) | Node::Unknown(_) | Node::Param(_) | Node::Frame(_) => {}
            Node::Index(a, _) | Node::Unary(_, a) => a.bind(params, is_field),
            Node::Binary { a, b, .. } => {
                a.bind(params, is_field);
                b.bind(params, is_field);
            }
            Node::Cond(c, a, b) => {
                c.bind(params, is_field);
                a.bind(params, is_field);
                b.bind(params, is_field);
            }
            Node::Call(_, args) | Node::List(args) => args.iter_mut().for_each(|a| a.bind(params, is_field)),
        }
    }

    /// Frames in place of the quoted names that are theirs ([`Expression::with_frames`]).
    fn bind_frames(&mut self, frames: &[Frame]) {
        if let Node::Unknown(name) = &self.node {
            if let Some(f) = name.strip_prefix('"').and_then(|n| n.strip_suffix('"')).and_then(|n| frames.iter().find(|f| f.name == n)) {
                self.node = Node::Frame(Box::new(f.clone()));
            }
            return;
        }
        match &mut self.node {
            Node::Num(_) | Node::Field(_) | Node::Var(_) | Node::Unknown(_) | Node::Param(_) | Node::Frame(_) => {}
            Node::Index(a, _) | Node::Unary(_, a) => a.bind_frames(frames),
            Node::Binary { a, b, .. } => {
                a.bind_frames(frames);
                b.bind_frames(frames);
            }
            Node::Cond(c, a, b) => {
                c.bind_frames(frames);
                a.bind_frames(frames);
                b.bind_frames(frames);
            }
            Node::Call(_, args) | Node::List(args) => args.iter_mut().for_each(|a| a.bind_frames(frames)),
        }
    }

    fn fields<'e>(&'e self, out: &mut Vec<(&'e str, usize, usize)>) {
        match &self.node {
            Node::Field(name) => out.push((name, self.start, self.end)),
            Node::Num(_) | Node::Var(_) | Node::Unknown(_) | Node::Param(_) | Node::Frame(_) => {}
            Node::Index(a, _) | Node::Unary(_, a) => a.fields(out),
            Node::Binary { a, b, .. } => {
                a.fields(out);
                b.fields(out);
            }
            Node::Cond(c, a, b) => {
                c.fields(out);
                a.fields(out);
                b.fields(out);
            }
            Node::Call(_, args) | Node::List(args) => args.iter().for_each(|a| a.fields(out)),
        }
    }
}

fn not_a_condition(src: &[char], c: &Expr, k: FieldKind) -> ExprError {
    error(src, c.start, c.end, format!("the condition before ? must be a number, not a {}", word(k)), to_number(k))
}

/// A parsed expression, ready to check against the fields there are and to evaluate.
#[derive(Clone, Debug)]
pub struct Expression {
    src: Vec<char>,
    root: Expr,
}

impl Expression {
    pub fn parse(text: &str) -> Result<Expression, ExprError> {
        let src: Vec<char> = text.chars().collect();
        if src.len() > MAX_LEN {
            return Err(error(&src, MAX_LEN, src.len(), format!("the expression is longer than {MAX_LEN} characters"), Some("split it into several field functions".into())));
        }
        let toks = lex(&src)?;
        let mut p = Parser { src: &src, toks, at: 0, depth: 0 };
        let root = p.ternary()?;
        if p.peek().tok != Tok::End {
            return Err(p.trailing());
        }
        if tree_depth(&root) > MAX_TREE {
            return Err(error(&src, 0, src.len(), "the expression has too many operations inside each other", Some("split it into several field functions".into())));
        }
        Ok(Expression { root, src })
    }

    /// The expression reading `params` where it names them: a `$Name` or `${Name}` that is no field
    /// (`is_field`), and a bare name that is no variable.
    pub fn with_parameters(mut self, params: &[Parameter], is_field: &dyn Fn(&str) -> bool) -> Expression {
        if !params.is_empty() {
            self.root.bind(params, is_field);
        }
        self
    }

    /// The expression reading `frames` where it names them in quotes (`radial($Velocity, "Propeller")`).
    pub fn with_frames(mut self, frames: &[Frame]) -> Expression {
        if !frames.is_empty() {
            self.root.bind_frames(frames);
        }
        self
    }

    /// The fields it reads, in order, each once.
    pub fn fields(&self) -> Vec<String> {
        let mut v: Vec<String> = vec![];
        for (name, ..) in self.refs() {
            if !v.iter().any(|n| n == name) {
                v.push(name.to_string());
            }
        }
        v
    }

    /// Every field reference with its place.
    fn refs(&self) -> Vec<(&str, usize, usize)> {
        let mut v = vec![];
        self.root.fields(&mut v);
        v
    }

    /// The kind of the result, with the fields of `catalog`.
    pub fn check(&self, catalog: &[FieldInfo]) -> Result<FieldKind, ExprError> {
        let names: Vec<&str> = catalog.iter().map(|i| i.name.as_str()).collect();
        let mut look = |name: &str| match catalog.iter().find(|i| i.name == name) {
            Some(i) => match &i.error {
                None => Ok(i.kind),
                Some(e) => Err((format!("field function \"{name}\" has a mistake"), Some(e.clone()))),
            },
            None => Err(unknown_field(name, &names)),
        };
        self.root.kind(&self.src, &mut look, &names)
    }

    /// The unit of the result where it follows simply from the fields it reads: that of a field,
    /// its components and length, of sums, choices, minima and maxima of alike values (a 0 goes with
    /// any unit), per metre for a gradient; none ("") for ratios of alike values and for functions
    /// of plain numbers such as `sin`. None where it does not follow: products and powers of values
    /// with a unit, and values with a unit times or over a number, which may convert the unit
    /// (`$Pressure / 1000` is in kPa). A field function without a unit counts as not known.
    pub fn unit(&self, catalog: &[FieldInfo]) -> Option<String> {
        self.unit_with(&|name| catalog.iter().find(|i| i.name == name).filter(|i| i.origin != Origin::Function || !i.unit.is_empty()).map(|i| i.unit.clone()))
    }

    /// [`Expression::unit`] with `units` giving the unit of a field, None when it is not known.
    pub(crate) fn unit_with(&self, units: &dyn Fn(&str) -> Option<String>) -> Option<String> {
        self.root.unit(units)
    }

    pub(crate) fn eval(&self, env: &dyn Env) -> Result<Col, String> {
        self.root.eval(env)
    }
}

/// What is wrong with the unit written on a field function whose expression gives values in
/// `gives` ([`Expression::unit`]): a unit of another kind ("written in N, the expression gives
/// Pa") or of another size ("written in kPa, the expression gives Pa, 1 kPa = 1000 Pa"), with the
/// unit to write instead. None when they agree, or when either is not known.
pub fn unit_note(written: &str, gives: Option<&str>) -> Option<(String, String)> {
    use fluidcraft_case::units::parse_unit;
    let (written, gives) = (written.trim(), gives?.trim());
    if written.is_empty() || written == gives {
        return None;
    }
    let ((w, wd), (g, gd)) = (parse_unit(written).ok()?, parse_unit(gives).ok()?);
    let shown = if gives.is_empty() { "no unit".to_string() } else { gives.to_string() };
    let message = if wd != gd {
        format!("written in {written}, the expression gives {shown}")
    } else if (w / g - 1.0).abs() > 1e-9 {
        format!("written in {written}, the expression gives {shown} (1 {written} = {} {shown})", fluidcraft_case::params::show(w / g))
    } else {
        return None;
    };
    Some((message, gives.to_string()))
}

/// The unit of a gradient: "Pa" → "Pa/m", "m/s" → "1/s", "m²/s" → "m/s", "" → "1/m".
pub(crate) fn per_metre(unit: &str) -> String {
    if unit.is_empty() {
        return "1/m".into();
    }
    if unit == "m" {
        return String::new();
    }
    if let Some(rest) = unit.strip_prefix("m/") {
        return format!("1/{rest}");
    }
    for (power, lower) in [("m²", "m"), ("m³", "m²")] {
        if let Some(rest) = unit.strip_prefix(power) {
            return format!("{lower}{rest}");
        }
    }
    format!("{unit}/m")
}

impl Expr {
    fn unit(&self, units: &dyn Fn(&str) -> Option<String>) -> Option<String> {
        let plain = Some(String::new());
        // all alike: that unit; a 0 goes with any (`$Pressure > 0 ? $Pressure : 0`)
        let same = |items: &[&Expr]| -> Option<String> {
            let mut unit: Option<String> = None;
            for e in items.iter().filter(|e| !matches!(e.node, Node::Num(v) if v == 0.0)) {
                let u = e.unit(units)?;
                if unit.as_ref().is_some_and(|w| *w != u) {
                    return None;
                }
                unit = Some(u);
            }
            Some(unit.unwrap_or_default())
        };
        let of_plain = |a: &Expr| a.unit(units).filter(|u| u.is_empty());
        // plain numbers give a plain number; with a unit, a factor may convert it (Pa to kPa)
        let both_plain = |a: &Expr, b: &Expr| of_plain(a).and(of_plain(b));
        match &self.node {
            Node::Num(_) => plain,
            Node::Field(name) => units(name),
            Node::Var(v) => Some(
                match v {
                    Var::X | Var::Y | Var::Z | Var::R | Var::L => "m",
                    Var::T => "s",
                    Var::Rho => "kg/m³",
                    Var::U => "m/s",
                    Var::P => "Pa",
                    Var::Nu => "m²/s",
                    Var::A => "m²",
                    Var::Pi | Var::E | Var::N | Var::Theta => "",
                }
                .into(),
            ),
            Node::Param(p) => Some(p.unit.clone()),
            Node::Frame(_) => plain,
            Node::Unknown(_) => None,
            Node::Index(a, _) => a.unit(units),
            Node::Unary('!', _) => plain,
            Node::Unary(_, a) => a.unit(units),
            Node::Binary { op, a, b, .. } => match op {
                Op::Add | Op::Sub => same(&[a, b]),
                Op::Mul | Op::Pow => both_plain(a, b),
                // a ratio of alike values has no unit
                Op::Div => (a.unit(units)? == b.unit(units)?).then(String::new),
                // comparisons and logic give 0 or 1
                _ => plain,
            },
            Node::Cond(_, a, b) => same(&[a, b]),
            Node::Call(f, args) => match f {
                Func::Radial | Func::Tangential | Func::Axial | Func::InFrame => args[0].unit(units),
                Func::RIn => Some("m".into()),
                Func::ThetaIn => plain,
                Func::Abs | Func::Mag | Func::Min | Func::Max | Func::Tr | Func::Transpose | Func::Sym | Func::Skew => same(&args.iter().collect::<Vec<_>>()),
                Func::Grad => args[0].unit(units).map(|u| per_metre(&u)),
                Func::Dot | Func::Cross | Func::Pow => both_plain(&args[0], &args[1]),
                Func::Sqrt | Func::Det => of_plain(&args[0]),
                Func::Unit | Func::Exp | Func::Ln | Func::Log10 | Func::Sin | Func::Cos | Func::Tan | Func::Asin | Func::Acos | Func::Atan | Func::Atan2 => plain,
            },
            Node::List(items) => same(&items.iter().collect::<Vec<_>>()),
        }
    }
}

/// Check an expression as the user types it: the kind of its result, or the first mistake with
/// where it is and what to write instead. Loops between field functions show in the catalog of an
/// [`crate::derived::Evaluator`] made with the edited functions (or in [`check_all`]).
pub fn check(expr: &str, catalog: &[FieldInfo]) -> Result<FieldKind, ExprError> {
    check_with(expr, catalog, &[])
}

/// [`check`] with the case's parameters, which the expression may read as numbers.
pub fn check_with(expr: &str, catalog: &[FieldInfo], params: &[Parameter]) -> Result<FieldKind, ExprError> {
    check_with_frames(expr, catalog, params, &[])
}

/// [`check_with`] with the case's frames, which the expression may name in quotes.
pub fn check_with_frames(expr: &str, catalog: &[FieldInfo], params: &[Parameter], frames: &[Frame]) -> Result<FieldKind, ExprError> {
    Expression::parse(expr)?.with_parameters(params, &|n| catalog.iter().any(|i| i.name == n)).with_frames(frames).check(catalog)
}

/// Check field functions together against the other fields (`base`: solver and derived fields):
/// syntax, names, kinds and loops between functions. One result per function; parameters that
/// come with them ([`parameter`]) are read as numbers and get none. A function named like a
/// `base` field is not reachable (the base field wins); [`crate::derived::Evaluator`] reports that.
pub fn check_all(functions: &[FieldFunction], base: &[FieldInfo]) -> Vec<Result<FieldKind, ExprError>> {
    let (functions, params) = split_parameters(functions);
    let (functions, frames) = split_frames(&functions);
    compile_all(&functions, base, &params, &frames).into_iter().map(|c| c.result.map(|(_, k)| k)).collect()
}

/// A field function, checked together with the others ([`compile_all`]).
pub(crate) struct Compiled {
    /// Its parsed expression and the kind of its values, or what is wrong with it.
    pub(crate) result: Result<(Expression, FieldKind), ExprError>,
    /// The unit written on it, else the one that follows from its expression
    /// ([`Expression::unit`]; other field functions without a unit count as not known), else "".
    pub(crate) unit: String,
}

pub(crate) fn compile_all(functions: &[FieldFunction], base: &[FieldInfo], params: &[Parameter], frames: &[Frame]) -> Vec<Compiled> {
    let n = functions.len();
    let is_field = |name: &str| base.iter().any(|b| b.name == name) || functions.iter().any(|f| f.name == name);
    let parsed: Vec<Result<Expression, ExprError>> =
        functions.iter().map(|f| Expression::parse(&f.expression).map(|e| e.with_parameters(params, &is_field).with_frames(frames))).collect();
    let index = |name: &str| if base.iter().any(|b| b.name == name) { None } else { functions.iter().position(|f| f.name == name) };
    // the functions each one uses, with the place of the reference
    let deps: Vec<Vec<(usize, usize, usize)>> =
        parsed.iter().map(|p| p.as_ref().map_or(vec![], |e| e.refs().into_iter().filter_map(|(name, s, t)| index(name).map(|j| (j, s, t))).collect())).collect();
    let mut memo: Vec<Option<Result<FieldKind, ExprError>>> = vec![None; n];
    for i in 0..n {
        let (Ok(e), Some(path)) = (&parsed[i], find_loop(i, &deps)) else { continue };
        let &(_, s, t) = deps[i].iter().find(|(j, ..)| *j == path[1]).expect("a loop starts with a reference");
        let names: Vec<&str> = path.iter().map(|&k| functions[k].name.as_str()).collect();
        let message =
            if path.len() == 2 { format!("field function \"{}\" uses itself", names[0]) } else { format!("field functions use each other in a loop: {}", names.join(" → ")) };
        memo[i] = Some(Err(error(&e.src, s, t, message, Some("a field function can use others, but not itself, also not through others".into()))));
    }
    // the others in an order where every function comes after those it uses (they form no loop),
    // depth first with a stack of (function, how many of the functions it uses are seen to)
    let mut order = vec![];
    let mut seen = vec![false; n];
    for first in 0..n {
        if seen[first] || memo[first].is_some() {
            continue;
        }
        seen[first] = true;
        let mut stack = vec![(first, 0)];
        while let Some(&(i, next)) = stack.last() {
            match deps[i].get(next) {
                Some(&(j, ..)) => {
                    stack.last_mut().expect("not empty").1 += 1;
                    if !seen[j] && memo[j].is_none() {
                        seen[j] = true;
                        stack.push((j, 0));
                    }
                }
                None => {
                    order.push(i);
                    stack.pop();
                }
            }
        }
    }
    let mut names: Vec<&str> = base.iter().map(|b| b.name.as_str()).collect();
    names.extend(functions.iter().map(|f| f.name.as_str()));
    let mut units: Vec<String> = functions.iter().map(|f| f.unit.trim().to_string()).collect();
    // how many functions deep each one goes: 1 for one that uses none
    let mut chain = vec![0; n];
    for i in order {
        let deepest = deps[i].iter().max_by_key(|&&(j, ..)| chain[j]);
        chain[i] = 1 + deepest.map_or(0, |&(j, ..)| chain[j]);
        let r = match &parsed[i] {
            Err(e) => Err(e.clone()),
            Ok(e) if chain[i] > MAX_CHAIN => {
                let &(_, s, t) = deepest.expect("a chain goes through a reference");
                let hint = "write some of the functions it goes through into one".to_string();
                Err(error(&e.src, s, t, format!("field functions use each other more than {MAX_CHAIN} deep here"), Some(hint)))
            }
            Ok(e) => {
                let mut look = |name: &str| {
                    if let Some(b) = base.iter().find(|b| b.name == name) {
                        return Ok(b.kind);
                    }
                    match index(name).map(|j| &memo[j]) {
                        Some(Some(Ok(k))) => Ok(*k),
                        Some(_) => Err((format!("field function \"{name}\" has a mistake"), Some(format!("fix \"{name}\" first")))),
                        None => Err(unknown_field(name, &names)),
                    }
                };
                e.root.kind(&e.src, &mut look, &names)
            }
        };
        if let (true, Ok(_), Ok(e)) = (units[i].is_empty(), &r, &parsed[i]) {
            // the functions it uses come first in the order, with their units
            let unit = e.unit_with(&|name| match base.iter().find(|b| b.name == name) {
                Some(b) => Some(b.unit.clone()),
                None => index(name).map(|j| units[j].clone()).filter(|u| !u.is_empty()),
            });
            units[i] = unit.unwrap_or_default();
        }
        memo[i] = Some(r);
    }
    parsed.into_iter().zip(memo).zip(units).map(|((p, k), unit)| Compiled { result: p.and_then(|e| Ok((e, k.expect("every function is checked")?))), unit }).collect()
}

/// The shortest way from function `i` back to itself through the functions it uses: `[i, ..., i]`.
fn find_loop(i: usize, deps: &[Vec<(usize, usize, usize)>]) -> Option<Vec<usize>> {
    // breadth first from i; `from[j]` is the function that reached j
    let mut from: Vec<Option<usize>> = vec![None; deps.len()];
    let mut queue = std::collections::VecDeque::from([i]);
    while let Some(k) = queue.pop_front() {
        for &(j, ..) in &deps[k] {
            if j == i {
                let mut path = vec![k];
                let mut at = k;
                while at != i {
                    at = from[at].expect("reached from i");
                    path.push(at);
                }
                path.reverse();
                path.push(i);
                return Some(path);
            }
            if from[j].is_none() {
                from[j] = Some(k);
                queue.push_back(j);
            }
        }
    }
    None
}

fn unknown_field(name: &str, names: &[&str]) -> (String, Option<String>) {
    let hint = suggest(name, names).map(|s| {
        if reference(s).starts_with("${") {
            format!("did you mean \"{s}\"? A name with spaces or signs goes in braces: {}", reference(s))
        } else {
            format!("did you mean \"{s}\"?")
        }
    });
    (format!("unknown field \"{name}\""), hint)
}

/// The name in `names` that `typed` most likely means: the same but for case, the start of a name
/// that goes on with a space or sign (`$Q-criterion` reads as `$Q`), one or two letters off, or a
/// name with more words after it ("velocity magnitude").
pub fn suggest<'n>(typed: &str, names: &[&'n str]) -> Option<&'n str> {
    let t: Vec<char> = typed.to_lowercase().chars().collect();
    if t.is_empty() {
        return None;
    }
    // `long` begins with `short`, as a whole word
    let begins = |long: &[char], short: &[char]| long.len() > short.len() && long[..short.len()] == *short && !word_char(long[short.len()]);
    let mut best: Option<(usize, &str)> = None;
    for &name in names {
        let n: Vec<char> = name.to_lowercase().chars().collect();
        let score = if n == t {
            0
        } else if begins(&n, &t) {
            1
        } else {
            let d = levenshtein(&t, &n);
            if d <= 1 + t.len() / 4 {
                d + 1
            } else if !n.is_empty() && begins(&t, &n) {
                // (of two such, the one with more of the words)
                1000 + t.len() - n.len()
            } else {
                continue;
            }
        };
        if best.is_none_or(|(s, _)| score < s) {
            best = Some((score, name));
        }
    }
    best.map(|(_, n)| n)
}

fn levenshtein(a: &[char], b: &[char]) -> usize {
    let mut row: Vec<usize> = (0..=b.len()).collect();
    for (i, ca) in a.iter().enumerate() {
        let mut diag = row[0];
        row[0] = i + 1;
        for (j, cb) in b.iter().enumerate() {
            let up = row[j + 1];
            row[j + 1] = if ca == cb { diag } else { 1 + diag.min(up).min(row[j]) };
            diag = up;
        }
    }
    row[b.len()]
}

// ---------------------------------------------------------------------------------------------
// Evaluation, a zone at a time

/// What an expression reads from the zone it is evaluated on.
pub(crate) trait Env {
    fn cells(&self) -> usize;
    /// A whole field by name (solver, derived or field function).
    fn field(&self, name: &str) -> Result<Field, String>;
    /// The gradient of a whole field by name, kept for reuse.
    fn field_gradient(&self, name: &str) -> Result<Field, String>;
    /// The gradient of computed values, `n` (1 or 3) per cell.
    fn gradient(&self, values: &[f64], n: usize) -> Vec<f64>;
    /// Cell centres in the global frame.
    fn centres(&self) -> Result<Field, String>;
    fn time(&self) -> f64;
    /// The step of the solution (time step or iteration).
    fn step(&self) -> u64;
    fn reference(&self) -> Reference;
}

/// The values of an expression over a zone: one value for all cells, or one per cell.
#[derive(Clone, Debug)]
pub(crate) enum Col {
    One(FieldKind, [f64; 9]),
    Cells(FieldKind, Arc<Vec<f64>>),
}

impl Col {
    fn number(v: f64) -> Col {
        let mut a = [0.0; 9];
        a[0] = v;
        Col::One(FieldKind::Scalar, a)
    }

    pub(crate) fn kind(&self) -> FieldKind {
        match self {
            Col::One(k, _) | Col::Cells(k, _) => *k,
        }
    }

    fn at(&self, c: usize) -> &[f64] {
        match self {
            Col::One(k, a) => &a[..k.components()],
            Col::Cells(k, v) => {
                let n = k.components();
                &v[c * n..(c + 1) * n]
            }
        }
    }

    /// One value per cell for `cells` cells.
    pub(crate) fn into_values(self, cells: usize) -> Arc<Vec<f64>> {
        match self {
            Col::Cells(_, v) => v,
            Col::One(k, a) => Arc::new(a[..k.components()].repeat(cells)),
        }
    }
}

/// `f(values of the arguments in one cell, result in that cell)` for every cell, in parallel for
/// big zones; once when every argument is the same in all cells.
fn map(cells: usize, args: &[&Col], kind: FieldKind, f: impl Fn(&[&[f64]], &mut [f64]) + Sync) -> Col {
    let k = kind.components();
    let cell = |c: usize, o: &mut [f64]| {
        let mut s: [&[f64]; 3] = [&[]; 3];
        for (i, a) in args.iter().enumerate() {
            s[i] = a.at(c);
        }
        f(&s[..args.len()], o);
    };
    if args.iter().all(|a| matches!(a, Col::One(..))) {
        let mut o = [0.0; 9];
        cell(0, &mut o[..k]);
        return Col::One(kind, o);
    }
    let mut out = vec![0.0; cells * k];
    if cells >= PARALLEL {
        out.par_chunks_mut(k).enumerate().with_min_len(4096).for_each(|(c, o)| cell(c, o));
    } else {
        out.chunks_mut(k).enumerate().for_each(|(c, o)| cell(c, o));
    }
    Col::Cells(kind, Arc::new(out))
}

fn truth(x: f64) -> bool {
    x != 0.0
}

fn flag(b: bool) -> f64 {
    if b {
        1.0
    } else {
        0.0
    }
}

impl Expr {
    /// The values of the expression in every cell, its operations from the innermost out with a
    /// stack of their own: only field functions it uses recurse (each evaluates its expression the
    /// same way), as many deep as they use each other.
    fn eval(&self, env: &dyn Env) -> Result<Col, String> {
        enum Step<'e> {
            Visit(&'e Expr),
            Apply(&'e Expr),
        }
        let n = env.cells();
        let mut todo = vec![Step::Visit(self)];
        let mut values: Vec<Col> = vec![];
        while let Some(step) = todo.pop() {
            match step {
                Step::Visit(e) => {
                    let parts: &[Expr] = match &e.node {
                        Node::Num(_) | Node::Field(_) | Node::Var(_) | Node::Unknown(_) | Node::Param(_) | Node::Frame(_) => {
                            values.push(leaf(&e.node, n, env)?);
                            continue;
                        }
                        Node::Call(Func::Grad, args) => {
                            // the gradient of a field by name is kept for reuse (it is also the "Velocity gradient")
                            if let Node::Field(name) = &args[0].node {
                                let g = env.field_gradient(name)?;
                                values.push(Col::Cells(g.kind, g.values));
                                continue;
                            }
                            args
                        }
                        Node::Index(a, _) | Node::Unary(_, a) => std::slice::from_ref(&**a),
                        Node::Binary { a, b, .. } => {
                            todo.extend([Step::Apply(e), Step::Visit(b), Step::Visit(a)]);
                            continue;
                        }
                        Node::Cond(c, a, b) => {
                            todo.extend([Step::Apply(e), Step::Visit(b), Step::Visit(a), Step::Visit(c)]);
                            continue;
                        }
                        Node::Call(_, args) | Node::List(args) => args,
                    };
                    // the parts from the left: the last pushed is the first evaluated
                    todo.push(Step::Apply(e));
                    todo.extend(parts.iter().rev().map(Step::Visit));
                }
                Step::Apply(e) => {
                    let parts = match &e.node {
                        Node::Binary { .. } => 2,
                        Node::Cond(..) => 3,
                        Node::Call(_, args) | Node::List(args) => args.len(),
                        _ => 1,
                    };
                    let args = values.split_off(values.len() - parts);
                    values.push(combine(&e.node, n, args, env)?);
                }
            }
        }
        Ok(values.pop().expect("an expression has a value"))
    }
}

/// The value of an operation from the values of its parts.
fn combine(node: &Node, n: usize, mut args: Vec<Col>, env: &dyn Env) -> Result<Col, String> {
    match node {
        Node::Index(_, i) => index(n, &args[0], *i),
        Node::Unary(sign, _) => Ok(unary(n, *sign, args.remove(0))),
        Node::Binary { op, .. } => binary_values(n, *op, &args[0], &args[1]),
        Node::Cond(..) => Ok(choose(n, &args[0], &args[1], &args[2])),
        Node::Call(Func::Grad, _) => gradient_of(n, args.remove(0), env),
        Node::Call(func, exprs) if func.of_frame() => {
            let Some(Node::Frame(f)) = exprs.last().map(|e| &e.node) else { return Err("the frame is not known here".into()) };
            frame_function(n, *func, f, &args, env)
        }
        Node::Call(func, _) => apply(n, *func, &args),
        Node::List(_) => Ok(list(n, &args)),
        Node::Num(_) | Node::Field(_) | Node::Var(_) | Node::Unknown(_) | Node::Param(_) | Node::Frame(_) => unreachable!("a leaf has no parts"),
    }
}

fn leaf(node: &Node, n: usize, env: &dyn Env) -> Result<Col, String> {
    Ok(match node {
        Node::Num(v) => Col::number(*v),
        Node::Field(name) => {
            let f = env.field(name)?;
            Col::Cells(f.kind, f.values)
        }
        Node::Var(v) => {
            let r = env.reference();
            match v {
                Var::X | Var::Y | Var::Z => {
                    let i = [Var::X, Var::Y, Var::Z].iter().position(|a| a == v).unwrap_or(0);
                    let p = Col::Cells(FieldKind::Vector, env.centres()?.values);
                    map(n, &[&p], FieldKind::Scalar, |x, o| o[0] = x[0][i])
                }
                Var::R | Var::Theta => {
                    let p = Col::Cells(FieldKind::Vector, env.centres()?.values);
                    if *v == Var::R {
                        map(n, &[&p], FieldKind::Scalar, |x, o| o[0] = x[0][0].hypot(x[0][1]))
                    } else {
                        map(n, &[&p], FieldKind::Scalar, |x, o| o[0] = x[0][1].atan2(x[0][0]))
                    }
                }
                Var::T => Col::number(env.time()),
                Var::N => Col::number(env.step() as f64),
                Var::Rho => Col::number(r.density),
                Var::U => Col::number(r.speed),
                Var::P => Col::number(r.pressure),
                Var::Nu => Col::number(r.viscosity),
                Var::L => Col::number(r.length),
                Var::A => Col::number(r.area),
                Var::Pi => Col::number(std::f64::consts::PI),
                Var::E => Col::number(std::f64::consts::E),
            }
        }
        Node::Frame(_) => Col::number(0.0),
        Node::Param(p) => match &p.value {
            Ok(v) => Col::number(*v),
            Err(e) => return Err(format!("parameter \"{}\" has a mistake: {e}", p.name)),
        },
        Node::Unknown(name) => return Err(format!("unknown name \"{name}\"")),
        _ => unreachable!("not a leaf"),
    })
}

fn index(n: usize, a: &Col, i: usize) -> Result<Col, String> {
    match a.kind() {
        FieldKind::Vector => Ok(map(n, &[a], FieldKind::Scalar, |x, o| o[0] = x[0][i])),
        FieldKind::Tensor => Ok(map(n, &[a], FieldKind::Vector, |x, o| o.copy_from_slice(&x[0][3 * i..3 * i + 3]))),
        FieldKind::Scalar => Err("a number has no components".into()),
    }
}

fn unary(n: usize, sign: char, a: Col) -> Col {
    match sign {
        '-' => map(n, &[&a], a.kind(), |x, o| o.iter_mut().zip(x[0]).for_each(|(o, v)| *o = -v)),
        '!' => map(n, &[&a], FieldKind::Scalar, |x, o| o[0] = if x[0][0].is_nan() { f64::NAN } else { flag(!truth(x[0][0])) }),
        _ => a,
    }
}

fn choose(n: usize, c: &Col, a: &Col, b: &Col) -> Col {
    map(n, &[c, a, b], a.kind(), |x, o| {
        if x[0][0].is_nan() {
            o.fill(f64::NAN);
        } else if truth(x[0][0]) {
            o.copy_from_slice(x[1]);
        } else {
            o.copy_from_slice(x[2]);
        }
    })
}

/// A vector from three numbers, or a tensor from three vectors as its rows.
fn list(n: usize, v: &[Col]) -> Col {
    let kind = if v[0].kind() == FieldKind::Scalar { FieldKind::Vector } else { FieldKind::Tensor };
    let k = v[0].kind().components();
    map(n, &[&v[0], &v[1], &v[2]], kind, |x, o| {
        for (part, row) in x.iter().enumerate() {
            o[part * k..(part + 1) * k].copy_from_slice(row);
        }
    })
}

fn binary_values(n: usize, op: Op, a: &Col, b: &Col) -> Result<Col, String> {
    use FieldKind::*;
    let (ka, kb) = (a.kind(), b.kind());
    Ok(match op {
        Op::Add | Op::Sub if ka == kb => {
            let s = if op == Op::Add { 1.0 } else { -1.0 };
            map(n, &[a, b], ka, move |x, o| {
                for (i, o) in o.iter_mut().enumerate() {
                    *o = x[0][i] + s * x[1][i];
                }
            })
        }
        Op::Mul => match (ka, kb) {
            (Scalar, _) => map(n, &[a, b], kb, |x, o| o.iter_mut().zip(x[1]).for_each(|(o, v)| *o = x[0][0] * v)),
            (_, Scalar) => map(n, &[a, b], ka, |x, o| o.iter_mut().zip(x[0]).for_each(|(o, v)| *o = v * x[1][0])),
            (Tensor, Vector) => map(n, &[a, b], Vector, |x, o| {
                for (i, o) in o.iter_mut().enumerate() {
                    *o = (0..3).map(|j| x[0][3 * i + j] * x[1][j]).sum();
                }
            }),
            (Tensor, Tensor) => map(n, &[a, b], Tensor, |x, o| {
                for (ij, o) in o.iter_mut().enumerate() {
                    let (i, j) = (ij / 3, ij % 3);
                    *o = (0..3).map(|k| x[0][3 * i + k] * x[1][3 * k + j]).sum();
                }
            }),
            _ => return Err(format!("cannot multiply a {} and a {}", word(ka), word(kb))),
        },
        Op::Div if kb == Scalar => map(n, &[a, b], ka, |x, o| o.iter_mut().zip(x[0]).for_each(|(o, v)| *o = v / x[1][0])),
        _ if ka == Scalar && kb == Scalar => map(n, &[a, b], Scalar, move |x, o| {
            let (p, q) = (x[0][0], x[1][0]);
            o[0] = match op {
                Op::Pow => p.powf(q),
                _ if p.is_nan() || q.is_nan() => f64::NAN,
                Op::Lt => flag(p < q),
                Op::Le => flag(p <= q),
                Op::Gt => flag(p > q),
                Op::Ge => flag(p >= q),
                Op::Eq => flag(p == q),
                Op::Ne => flag(p != q),
                Op::And => flag(truth(p) && truth(q)),
                Op::Or => flag(truth(p) || truth(q)),
                Op::Add | Op::Sub | Op::Mul | Op::Div => unreachable!("handled above"),
            };
        }),
        _ => return Err(format!("{} does not work on a {} and a {}", op.symbol(), word(ka), word(kb))),
    })
}

fn gradient_of(n: usize, a: Col, env: &dyn Env) -> Result<Col, String> {
    let kind = match a.kind() {
        FieldKind::Scalar => FieldKind::Vector,
        FieldKind::Vector => FieldKind::Tensor,
        FieldKind::Tensor => return Err("grad takes a number or a vector field".into()),
    };
    let k = a.kind().components();
    let values = a.into_values(n);
    Ok(Col::Cells(kind, Arc::new(env.gradient(&values, k))))
}

/// `radial`, `tangential`, `axial`, `in_frame`, `r_in` and `theta_in`: values read in frame `f`
/// at the cell centres. `args` are the values of the function's parts, the frame last.
fn frame_function(n: usize, func: Func, f: &Frame, args: &[Col], env: &dyn Env) -> Result<Col, String> {
    use FieldKind::*;
    let axes = f.axes().ok_or_else(|| format!("frame \"{}\" has axes that are zero or along each other", f.name))?;
    let p = Col::Cells(Vector, env.centres()?.values);
    // the axes the radial, tangential and axial components are along at a point
    let cylindrical = |at: &[f64]| {
        let d = [0, 1, 2].map(|i| at[i] - f.origin[i]);
        let (lx, ly) = ((0..3).map(|i| d[i] * axes[0][i]).sum::<f64>(), (0..3).map(|i| d[i] * axes[1][i]).sum::<f64>());
        let r = lx.hypot(ly);
        let (c, s) = if r > 1e-12 { (lx / r, ly / r) } else { (1.0, 0.0) };
        [[0, 1, 2].map(|i| c * axes[0][i] + s * axes[1][i]), [0, 1, 2].map(|i| -s * axes[0][i] + c * axes[1][i]), axes[2]]
    };
    let along = |v: &[f64], a: &[f64; 3]| v[0] * a[0] + v[1] * a[1] + v[2] * a[2];
    Ok(match func {
        Func::RIn | Func::ThetaIn => map(n, &[&p], Scalar, |x, o| {
            let d = [0, 1, 2].map(|i| x[0][i] - f.origin[i]);
            let (lx, ly) = ((0..3).map(|i| d[i] * axes[0][i]).sum::<f64>(), (0..3).map(|i| d[i] * axes[1][i]).sum::<f64>());
            o[0] = if func == Func::RIn { lx.hypot(ly) } else { ly.atan2(lx) };
        }),
        Func::Radial | Func::Tangential | Func::Axial => {
            let k = match func {
                Func::Radial => 0,
                Func::Tangential => 1,
                _ => 2,
            };
            map(n, &[&args[0], &p], Scalar, |x, o| o[0] = along(x[0], &cylindrical(x[1])[k]))
        }
        _ => {
            let cyl = f.kind == fluidcraft_case::setup::FrameKind::Cylindrical;
            map(n, &[&args[0], &p], Vector, |x, o| {
                let a = if cyl { cylindrical(x[1]) } else { axes };
                for (k, o) in o.iter_mut().enumerate() {
                    *o = along(x[0], &a[k]);
                }
            })
        }
    })
}

fn apply(n: usize, func: Func, v: &[Col]) -> Result<Col, String> {
    use FieldKind::*;
    if let Some(f) = func.of_numbers() {
        return Ok(map(n, &[&v[0]], Scalar, |x, o| o[0] = f(x[0][0])));
    }
    Ok(match func {
        Func::Radial | Func::Tangential | Func::Axial | Func::InFrame | Func::RIn | Func::ThetaIn => return Err("a frame function needs its frame".into()),
        Func::Atan2 => map(n, &[&v[0], &v[1]], Scalar, |x, o| o[0] = x[0][0].atan2(x[1][0])),
        Func::Pow => map(n, &[&v[0], &v[1]], Scalar, |x, o| o[0] = x[0][0].powf(x[1][0])),
        Func::Min | Func::Max => {
            let min = func == Func::Min;
            let mut acc = v[0].clone();
            for b in &v[1..] {
                acc = map(n, &[&acc, b], Scalar, |x, o| {
                    let (p, q) = (x[0][0], x[1][0]);
                    o[0] = if p.is_nan() || q.is_nan() {
                        f64::NAN
                    } else if min {
                        p.min(q)
                    } else {
                        p.max(q)
                    };
                });
            }
            acc
        }
        Func::Mag => map(n, &[&v[0]], Scalar, |x, o| o[0] = x[0].iter().map(|a| a * a).sum::<f64>().sqrt()),
        Func::Dot => map(n, &[&v[0], &v[1]], Scalar, |x, o| o[0] = (0..3).map(|i| x[0][i] * x[1][i]).sum()),
        Func::Cross => map(n, &[&v[0], &v[1]], Vector, |x, o| {
            let (a, b) = (x[0], x[1]);
            o.copy_from_slice(&[a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]);
        }),
        Func::Unit => map(n, &[&v[0]], Vector, |x, o| {
            let l = x[0].iter().map(|a| a * a).sum::<f64>().sqrt();
            o.iter_mut().zip(x[0]).for_each(|(o, a)| *o = a / l);
        }),
        Func::Tr => map(n, &[&v[0]], Scalar, |x, o| o[0] = x[0][0] + x[0][4] + x[0][8]),
        Func::Det => map(n, &[&v[0]], Scalar, |x, o| {
            let t = x[0];
            o[0] = t[0] * (t[4] * t[8] - t[5] * t[7]) - t[1] * (t[3] * t[8] - t[5] * t[6]) + t[2] * (t[3] * t[7] - t[4] * t[6]);
        }),
        Func::Transpose | Func::Sym | Func::Skew => map(n, &[&v[0]], Tensor, |x, o| {
            for (ij, o) in o.iter_mut().enumerate() {
                let (a, b) = (x[0][ij], x[0][3 * (ij % 3) + ij / 3]);
                *o = match func {
                    Func::Transpose => b,
                    Func::Sym => 0.5 * (a + b),
                    _ => 0.5 * (a - b),
                };
            }
        }),
        _ => return Err("unknown function".into()),
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::data::{FieldSet, Values};
    use crate::derived::tests::solution;
    use crate::derived::{Evaluator, Origin};
    use crate::grad::tests::{block, lattice};
    use fluidcraft_case::motion::{quat_axis_angle, Transform};
    use fluidcraft_case::scene::{Component, FieldRef};
    use fluidcraft_mesh::block::CellShape;

    fn ff(name: &str, expression: &str) -> FieldFunction {
        FieldFunction { name: name.into(), expression: expression.into(), unit: String::new() }
    }

    /// A 3×3×3 lattice with velocity (y, 2x, 3) and pressure 100 + 60 y.
    fn set() -> FieldSet {
        solution(lattice([3, 3, 3], 0.5), &|r| [r[1], 2.0 * r[0], 3.0], &|r| 100.0 + 60.0 * r[1])
    }

    /// The value of `expr` in every cell of zone 0.
    fn eval_on(set: &FieldSet, expr: &str) -> Vec<f64> {
        let f = [ff("f", expr)];
        let ev = Evaluator::new(set, &f);
        if let Some(e) = &ev.info("f").unwrap().error {
            panic!("{expr}: {e}");
        }
        ev.field(0, "f").unwrap().values.to_vec()
    }

    /// The value of an expression that is the same everywhere.
    fn value(expr: &str) -> Vec<f64> {
        let s = set();
        let v = eval_on(&s, expr);
        let k = v.len() / s.zones[0].n_cells();
        v[..k].to_vec()
    }

    fn num(expr: &str) -> f64 {
        value(expr)[0]
    }

    fn near(a: f64, b: f64) -> bool {
        (a - b).abs() <= 1e-12 * (1.0 + b.abs())
    }

    #[test]
    fn arithmetic_and_precedence() {
        assert_eq!(num("1 + 2 * 3"), 7.0);
        assert_eq!(num("(1 + 2) * 3"), 9.0);
        assert_eq!(num("2^3^2"), 512.0);
        assert_eq!(num("-2^2"), -4.0);
        assert_eq!(num("2^-1"), 0.5);
        assert_eq!(num("1e-3 * 1000"), 1.0);
        assert_eq!(num(".5 + 2.5E1"), 25.5);
        assert_eq!(num("7 - 2 - 1"), 4.0);
        assert_eq!(num("8 / 2 / 2"), 2.0);
        assert_eq!(num("--3"), 3.0);
        assert_eq!(num("+3"), 3.0);
    }

    #[test]
    fn comparisons_logic_and_choices() {
        assert_eq!(num("3 > 2"), 1.0);
        assert_eq!(num("2 >= 3"), 0.0);
        assert_eq!(num("2 <= 2 && 1 < 2"), 1.0);
        assert_eq!(num("1 == 2 || 2 != 2"), 0.0);
        assert_eq!(num("!0 + !5"), 1.0);
        assert_eq!(num("1 + 1 == 2"), 1.0);
        assert_eq!(num("1 ? 2 : 3"), 2.0);
        assert_eq!(num("0 ? 1 : 0 ? 2 : 3"), 3.0);
        assert_eq!(num("2 > 1 ? 10 : 20"), 10.0);
        // an undefined value in a comparison or condition stays undefined
        assert!(num("sqrt(-1) > 0").is_nan());
        assert!(num("sqrt(-1) ? 1 : 2").is_nan());
        assert!(num("min(1, sqrt(-1))").is_nan());
    }

    #[test]
    fn functions_constants_and_reference_values() {
        assert!(near(num("atan2(1, 1)"), std::f64::consts::FRAC_PI_4));
        assert!(near(num("sin(pi / 2) + cos(0) + tan(0)"), 2.0));
        assert!(near(num("asin(1) + acos(1) + atan(1)"), 0.75 * std::f64::consts::PI));
        assert!(near(num("ln(e) + log10(1000) + exp(0)"), 5.0));
        assert_eq!(num("abs(-3) + sqrt(16)"), 7.0);
        assert_eq!(num("min(3, 1, 2) + max(3, 1, 2)"), 4.0);
        assert_eq!(num("pow(2, 10)"), 1024.0);
        // the solution's time, step and reference values: ρ 1.2, U 10, p 100
        assert_eq!(num("t"), 2.5);
        assert_eq!(num("n"), 0.0);
        assert!(near(num("0.5 * rho_ref * U_ref^2 + p_ref"), 160.0));
        assert!(near(num("nu_ref + L_ref + A_ref"), 1.5e-5 + 2.0));
    }

    #[test]
    fn vectors_and_tensors() {
        assert_eq!(num("mag([3, 4, 0])"), 5.0);
        assert_eq!(num("dot([1, 2, 3], [4, 5, 6])"), 32.0);
        assert_eq!(value("cross([1, 0, 0], [0, 1, 0])"), vec![0.0, 0.0, 1.0]);
        assert_eq!(value("unit([0, 3, 4])"), vec![0.0, 0.6, 0.8]);
        assert_eq!(num("unit([0, 3, 4])[2]"), 0.8);
        assert_eq!(value("2 * [1, 2, 3] - [1, 1, 1] / 1"), vec![1.0, 3.0, 5.0]);
        assert_eq!(value("-[1, 2, 3]"), vec![-1.0, -2.0, -3.0]);
        let t = "[[1, 2, 3], [4, 5, 6], [7, 8, 10]]";
        assert_eq!(num(&format!("tr({t})")), 16.0);
        assert!(near(num(&format!("det({t})")), -3.0));
        assert_eq!(value(&format!("transpose({t})[0]")), vec![1.0, 4.0, 7.0]);
        assert_eq!(num(&format!("{t}[1][2]")), 6.0);
        assert_eq!(value(&format!("sym({t})[0]")), vec![1.0, 3.0, 5.0]);
        assert_eq!(value(&format!("skew({t})[0]")), vec![0.0, -1.0, -2.0]);
        assert_eq!(value(&format!("{t} * [1, 0, 1]")), vec![4.0, 10.0, 17.0]);
        assert_eq!(value(&format!("({t} * {t})[0]")), vec![30.0, 36.0, 45.0]);
        assert_eq!(num(&format!("mag({t} - {t})")), 0.0);
        assert_eq!(num("$Velocity[2] > 2 ? 1 : 0"), 1.0);
    }

    #[test]
    fn fields_components_and_positions() {
        let s = set();
        let z = &s.zones[0];
        let speed = eval_on(&s, "mag($Velocity)");
        let ux = eval_on(&s, "$Velocity[0]");
        let star = eval_on(&s, "$$Velocity[1] + ${Pressure}");
        let cp = eval_on(&s, "${Pressure coefficient} - (y)");
        for c in 0..z.n_cells() {
            let r = z.mesh.cell_centre(c);
            assert!(near(speed[c], (r[1] * r[1] + 4.0 * r[0] * r[0] + 9.0).sqrt()));
            assert_eq!(ux[c], r[1]);
            assert!(near(star[c], 2.0 * r[0] + 100.0 + 60.0 * r[1]));
            assert!(cp[c].abs() < 1e-12);
        }
        // x, y, z are in the global frame: the zone turned a quarter about z and moved
        let mut s = s.clone();
        s.zones[0].transform = Transform { rotation: quat_axis_angle([0.0, 0.0, 1.0], std::f64::consts::FRAC_PI_2), translation: [10.0, 0.0, 0.0] };
        let x = eval_on(&s, "x");
        let y = eval_on(&s, "y");
        for c in 0..z.n_cells() {
            let r = z.mesh.cell_centre(c);
            assert!(near(x[c], 10.0 - r[1]) && near(y[c], r[0]), "cell {c}");
        }
    }

    #[test]
    fn gradients_of_fields_and_of_expressions() {
        let s = set();
        let n = s.zones[0].n_cells();
        // p = 100 + 60 y: ∇p = (0, 60, 0)
        assert_eq!(&eval_on(&s, "grad($Pressure)")[..3], &[0.0, 60.0, 0.0]);
        // u = (y, 2x, 3): ∂u/∂y = 1, ∂v/∂x = 2, divergence 0
        let g = eval_on(&s, "grad($Velocity)");
        assert_eq!(g.len(), 9 * n);
        assert_eq!(&g[..9], &[0.0, 1.0, 0.0, 2.0, 0.0, 0.0, 0.0, 0.0, 0.0]);
        assert!(eval_on(&s, "tr(grad($Velocity))").iter().all(|d| d.abs() < 1e-12));
        assert!(eval_on(&s, "grad($Velocity)[1][0] - grad($Velocity[1])[0]").iter().all(|d| d.abs() < 1e-12));
        // the gradient of an expression; x² is exact inside the lattice (central differences)
        let g = eval_on(&s, "grad(x * x + 3 * z)");
        let c = 13; // the middle cell
        assert!(near(g[3 * c], 2.0 * s.zones[0].mesh.cell_centre(c)[0]) && near(g[3 * c + 2], 3.0));
        // the same as the derived field, by name or by grad
        let ev = Evaluator::new(&s, &[]);
        let q = ev.scalar(0, &FieldRef::new("Q-criterion")).unwrap();
        let f = [ff("q", "0.5 * (mag(skew(grad($Velocity)))^2 - mag(sym(grad($Velocity)))^2)")];
        let mine = Evaluator::new(&s, &f).scalar(0, &FieldRef::new("q")).unwrap();
        assert!(q.iter().zip(&mine).all(|(a, b)| near(*a, *b)));
        // Q = ½(|Ω|² − |S|²) for u = (y, 2x, 3): Ω_xy = -½, S_xy = 3/2 → ½(2·¼ − 2·9/4) = -2
        assert!(q.iter().all(|v| near(*v, -2.0)));
    }

    #[test]
    fn a_function_of_a_function() {
        let s = set();
        let mut f = vec![ff("Double p", "2 * $Pressure"), ff("Plus one", "${Double p} + 1"), ff("Speed", "mag($Velocity)")];
        f[0].unit = "Pa".into();
        let ev = Evaluator::new(&s, &f);
        let v = ev.scalar(0, &FieldRef::new("Plus one")).unwrap();
        let p = ev.scalar(0, &FieldRef::new("Pressure")).unwrap();
        assert!(v.iter().zip(&p).all(|(a, p)| near(*a, 2.0 * p + 1.0)));
        // the unit is the one written on the function (Pa + 1 has none that follows); the solver's
        // and derived ones pass through
        assert_eq!(ev.unit("Double p"), "Pa");
        assert_eq!(ev.unit("Plus one"), "");
        assert_eq!(ev.unit("Pressure"), "Pa");
        assert_eq!(ev.unit("Vorticity"), "1/s");
        let info = ev.info("Plus one").unwrap();
        assert_eq!((info.origin, info.kind), (Origin::Function, FieldKind::Scalar));
        assert!(info.description.contains("${Double p} + 1"));
        // functions work wherever a field name does, with components and ranges
        let f = vec![ff("Twice u", "2 * $Velocity")];
        let ev = Evaluator::new(&s, &f);
        assert_eq!(ev.info("Twice u").unwrap().kind, FieldKind::Vector);
        assert_eq!(ev.scalar(0, &FieldRef::component("Twice u", Component::Z)).unwrap(), vec![6.0; 27]);
        assert_eq!(ev.vector(0, "Twice u").unwrap()[0][2], 6.0);
        assert_eq!(ev.range(&FieldRef::component("Twice u", Component::Z)), Some((6.0, 6.0)));
        // a function that is the same everywhere fills every cell
        let f = vec![ff("Two", "1 + 1")];
        assert_eq!(Evaluator::new(&s, &f).scalar(0, &FieldRef::new("Two")).unwrap(), vec![2.0; 27]);
    }

    #[test]
    fn loops_between_functions_are_errors_that_name_them() {
        let s = set();
        let f = vec![ff("A", "$B + 1"), ff("B", "2 * $A"), ff("C", "$A"), ff("D", "$D * 2"), ff("E", "$Pressure")];
        let ev = Evaluator::new(&s, &f);
        let e = |n: &str| ev.info(n).unwrap().error.clone();
        assert!(e("A").unwrap().contains("loop: A → B → A"), "{:?}", e("A"));
        assert!(e("B").unwrap().contains("loop: B → A → B"), "{:?}", e("B"));
        assert!(e("C").unwrap().contains("\"A\" has a mistake"), "{:?}", e("C"));
        assert!(e("D").unwrap().contains("\"D\" uses itself"), "{:?}", e("D"));
        assert_eq!(e("E"), None);
        assert!(ev.field(0, "A").unwrap_err().contains("loop"));
        assert!(ev.field(0, "E").is_ok());
        // a longer loop, with the place of the reference
        let f = vec![ff("P", "1 + $Q"), ff("Q", "$R"), ff("R", "${P} * 2")];
        let r = check_all(&f, &Evaluator::new(&s, &[]).catalog());
        let err = r[0].as_ref().unwrap_err();
        assert!(err.message.contains("P → Q → R → P"), "{err}");
        assert_eq!((err.line, err.column), (1, 6));
        assert!(r.iter().all(|r| r.is_err()));
    }

    #[test]
    fn long_chains_of_functions_are_errors_and_the_longest_allowed_fits_a_small_stack() {
        // F1 = 1, F2 = $F1 + 1 + ... + 1 with as many operations as one expression may have, ...,
        // and one in brackets nested as deep as they may be
        let terms = " + 1".repeat(MAX_TREE - 1);
        let mut f = vec![ff("F1", "1")];
        for k in 2..=MAX_CHAIN + 1 {
            f.push(ff(&format!("F{k}"), &format!("$F{}{terms}", k - 1)));
        }
        let nested = MAX_DEPTH - 1;
        f.push(ff("Nested", &format!("{}$F{}{}", "(".repeat(nested), MAX_CHAIN - 1, ")".repeat(nested))));
        let s = set();
        // checking and evaluating them recurse: on a thread with half the stack rayon's threads have
        let small = std::thread::Builder::new().stack_size(1 << 20);
        let (e, v, w) = std::thread::scope(|sc| {
            let run = || {
                let ev = Evaluator::new(&s, &f);
                (ev.info(&format!("F{}", MAX_CHAIN + 1)).unwrap().error.clone(), ev.field(0, &format!("F{MAX_CHAIN}")), ev.field(0, "Nested"))
            };
            small.spawn_scoped(sc, run).unwrap().join().unwrap()
        });
        let e = e.expect("too long a chain");
        assert!(e.contains(&format!("more than {MAX_CHAIN} deep")) && e.contains("at 1:2"), "{e}");
        let value = |k: usize| 1.0 + ((k - 1) * (MAX_TREE - 1)) as f64;
        assert_eq!(v.unwrap().values[0], value(MAX_CHAIN));
        assert_eq!(w.unwrap().values[0], value(MAX_CHAIN - 1));
    }

    #[test]
    fn names_that_clash_are_reported() {
        let s = set();
        let f = vec![ff("Pressure", "1"), ff("Vorticity", "2"), ff("Mine", "3"), ff("Mine", "4"), ff(" ", "5")];
        let cat = Evaluator::new(&s, &f).catalog();
        let funcs: Vec<_> = cat.iter().filter(|i| i.origin == Origin::Function).collect();
        assert!(funcs[0].error.as_ref().unwrap().contains("exists already"));
        assert!(funcs[1].error.as_ref().unwrap().contains("exists already"));
        assert_eq!(funcs[2].error, None);
        assert!(funcs[3].error.as_ref().unwrap().contains("another field function"));
        assert!(funcs[4].error.as_ref().unwrap().contains("no name"));
        // the solver's field is what the name means
        let ev = Evaluator::new(&s, &f);
        assert_eq!(ev.scalar(0, &FieldRef::new("Pressure")).unwrap(), s.zones[0].fields[1].values.to_vec());
        assert_eq!(ev.scalar(0, &FieldRef::new("Mine")).unwrap(), vec![3.0; 27]);
    }

    /// The catalog of `set()` with its derived fields.
    fn catalog() -> Vec<FieldInfo> {
        Evaluator::new(Box::leak(Box::new(set())), &[]).catalog()
    }

    fn err(expr: &str) -> ExprError {
        check(expr, &catalog()).expect_err(expr)
    }

    #[test]
    fn checks_give_the_kind() {
        let cat = catalog();
        assert_eq!(check("$Pressure / 1000", &cat), Ok(FieldKind::Scalar));
        assert_eq!(check("$Velocity", &cat), Ok(FieldKind::Vector));
        assert_eq!(check("grad($Velocity)", &cat), Ok(FieldKind::Tensor));
        assert_eq!(check("grad(grad($Pressure))", &cat), Ok(FieldKind::Tensor));
        assert_eq!(check("${Velocity gradient}[0]", &cat), Ok(FieldKind::Vector));
        assert_eq!(check("${Velocity gradient} * $Velocity", &cat), Ok(FieldKind::Vector));
        assert_eq!(check("x > 0 ? $Velocity : -$Velocity", &cat), Ok(FieldKind::Vector));
        assert_eq!(check("[$Velocity, $Velocity, [x, y, z]]", &cat), Ok(FieldKind::Tensor));
        assert_eq!(check("(\n  $Pressure\n  - p_ref\n) / 2", &cat), Ok(FieldKind::Scalar));
        let e = Expression::parse("$Pressure + ${Q-criterion} * $Pressure").unwrap();
        assert_eq!(e.fields(), vec!["Pressure", "Q-criterion"]);
    }

    #[test]
    fn unknown_names_say_where_and_suggest() {
        let e = err("$Presure * 2");
        assert_eq!(e.to_string(), "unknown field \"Presure\" at 1:2; did you mean \"Pressure\"?");
        assert_eq!((e.start, e.end), (1, 8));
        let e = err("1 + ${pressure coeficient}");
        assert_eq!((e.line, e.column), (1, 7));
        assert!(e.hint.unwrap().contains("${Pressure coefficient}"));
        // a name with a sign, written without braces
        let e = err("$Q-criterion");
        assert!(e.hint.as_ref().unwrap().contains("${Q-criterion}"), "{e}");
        let e = err("mag($Velocity) +\n  $Vorticty");
        assert_eq!((e.line, e.column), (2, 4));
        assert!(e.to_string().contains("did you mean \"Vorticity\""));
        let e = err("Pressure * 2");
        assert!(e.to_string().contains("fields start with $: $Pressure"), "{e}");
        let e = err("u_ref * 2");
        assert!(e.to_string().contains("did you mean U_ref?"), "{e}");
        let e = err("sqr(2)");
        assert!(e.to_string().contains("unknown function \"sqr\"") && e.to_string().contains("did you mean sqrt?"), "{e}");
        assert!(err("log(2)").to_string().contains("ln") && err("log(2)").to_string().contains("log10"));
        assert!(err("$Nothing").hint.is_none());
    }

    #[test]
    fn kinds_that_do_not_fit_are_explained() {
        let e = err("$Velocity + 1");
        assert!(e.message.contains("cannot add a vector and a number") && e.hint.as_ref().unwrap().contains("mag("), "{e}");
        assert_eq!(e.column, 11);
        assert!(err("$Velocity * $Velocity").to_string().contains("dot(a, b)"));
        assert!(err("sqrt($Velocity)").to_string().contains("sqrt takes numbers, not a vector"));
        assert!(err("1 / $Velocity").to_string().contains("cannot divide by a vector"));
        assert!(err("$Velocity > 1").to_string().contains("> works on numbers"));
        assert!(err("$Pressure[0]").to_string().contains("a number has no component"));
        assert!(err("tr($Velocity)").to_string().contains("tr takes a tensor"));
        assert!(err("dot($Velocity, 1)").to_string().contains("dot takes vectors"));
        assert!(err("grad(grad($Velocity))").to_string().contains("grad takes a number or a vector"));
        assert!(err("$Velocity ? 1 : 0").to_string().contains("condition"));
        assert!(err("x > 0 ? $Velocity : 0").to_string().contains("both sides"));
        assert!(err("[1, $Velocity, 2]").to_string().contains("all be numbers"));
        assert!(err("!$Velocity").to_string().contains("! works on numbers"));
        assert!(err("$Velocity * ${Velocity gradient}").to_string().contains("T * v"));
    }

    #[test]
    fn syntax_mistakes_say_where_and_what_to_write() {
        let cases: [(&str, &str, usize); 17] = [
            ("", "empty", 1),
            ("1 +", "missing after \"+\"", 4),
            ("(1 + 2", "( at 1:1 is not closed", 7),
            ("1 + 2)", "no (", 6),
            ("2 x", "operator is missing", 3),
            ("$Pressure coefficient", "operator is missing", 11),
            ("$", "$ must be followed", 1),
            ("${Pressure", "not closed", 1),
            ("2 ** 3", "^", 3),
            ("1 = 2", "==", 3),
            ("1 < x < 2", "chained", 7),
            ("$Velocity[3]", "no component 3", 11),
            ("$Velocity[x]", "plain number", 11),
            ("[1, 2]", "3 components", 1),
            ("atan2(1)", "takes 2 values", 1),
            ("1 ? 2", ": after", 6),
            ("min(1 2)", ", or )", 7),
        ];
        let cat = catalog();
        for (expr, says, column) in cases {
            let e = check(expr, &cat).expect_err(expr);
            assert!(e.to_string().contains(says), "{expr:?}: {e}");
            assert_eq!(e.column, column, "{expr:?}: {e}");
        }
        assert!(err("2 x").hint.unwrap().contains("*"));
        assert!(err("$Pressure coefficient").hint.unwrap().contains("${Pressure coefficient}"));
        assert!(err("sin x").hint.unwrap().contains("sin(...)"));
        let deep = format!("{}1{}", "(".repeat(500), ")".repeat(500));
        assert!(err(&deep).to_string().contains("nested too deeply"));
        assert!(err(&"-".repeat(500)).to_string().contains("nested too deeply"));
        // a long sum is a deep tree too; a hundred terms are fine
        assert!(err(&format!("1{}", " + 1".repeat(200))).to_string().contains("too many operations"));
        assert_eq!(check(&format!("1{}", " + 1".repeat(100)), &cat), Ok(FieldKind::Scalar));
        assert!(err(&"1".repeat(MAX_LEN + 1)).to_string().contains("longer than"));
    }

    /// The case's parameters are numbers in field functions, by name or as a `$Name` that no field
    /// has: a field of the same name wins over `$Name`, a variable over a bare name. Their units
    /// carry through, and one with a mistake says so.
    #[test]
    fn parameters_are_numbers_where_no_field_has_their_name() {
        let mut s = set();
        s.step = 40;
        let f = [
            ff("Ratio", "$Velocity[2] / U_inf"),
            ff("Twice", "${U_inf} * 2 + $U_inf"),
            ff("Gauge", "$Pressure - p_inf"),
            ff("Field wins", "$Pressure"),
            ff("Bare", "Pressure + ${t} + t + n"),
            ff("Own", "$Speed + Speed"),
            ff("Speed", "mag($Velocity) * 0"),
            ff("Broken", "1 + broken"),
            parameter("U_inf", Ok(1.5), "m/s"),
            parameter("p_inf", Ok(100.0), "Pa"),
            parameter("Pressure", Ok(1.0), "Pa"),
            parameter("t", Ok(7.0), "s"),
            parameter("Speed", Ok(4.0), "m/s"),
            parameter("tiny", Ok(1e-300), ""),
            parameter("broken", Err("unknown parameter \"Uinf\"".into()), ""),
        ];
        let ev = Evaluator::new(&s, &f);
        let at = |name: &str| ev.field(0, name).unwrap_or_else(|e| panic!("{name}: {e}")).values[0];
        let p0 = 100.0 + 60.0 * s.zones[0].mesh.cell_centre(0)[1];
        assert_eq!((at("Ratio"), ev.unit("Ratio").as_str()), (2.0, ""));
        assert_eq!(at("Twice"), 4.5);
        assert!(near(at("Gauge"), p0 - 100.0) && ev.unit("Gauge") == "Pa");
        assert_eq!(at("Field wins"), p0);
        // a bare name: the variable t, else the parameter; ${t} is the parameter, as no field is t
        assert_eq!(at("Bare"), 1.0 + 7.0 + 2.5 + 40.0);
        // a field function of the parameter's name wins over $Speed
        assert_eq!(at("Own"), 4.0);
        let e = ev.info("Broken").unwrap().error.clone().unwrap();
        assert!(e.contains("parameter \"broken\" has a mistake: unknown parameter \"Uinf\""), "{e}");
        // no catalog lists a parameter; what is typed reads them too
        assert!(ev.catalog().iter().all(|i| !["U_inf", "p_inf", "t", "tiny"].contains(&i.name.as_str()) && !i.name.starts_with('\0')));
        assert_eq!(ev.check("U_inf * 2"), Ok(FieldKind::Scalar));
        assert_eq!(ev.evaluate(0, "tiny").unwrap().values[0], 1e-300);
        assert!(check("U_inf", &ev.catalog()).unwrap_err().message.contains("unknown name"));
        assert!(ev.check("U_inff").unwrap_err().hint.unwrap().contains("a parameter is written by its name"));
        let (own, params) = split_parameters(&f);
        assert_eq!((own.len(), params.len()), (8, 7));
        assert_eq!(check_all(&f, &ev.catalog()).len(), 8);
    }

    #[test]
    fn a_function_reads_others_and_parameters() {
        let f = ff("Ratio", "$Speed / U_inf + ${Pressure drop} * 0");
        let read = |g: &FieldFunction| reads(&f, g);
        assert!(read(&ff("Speed", "mag($Velocity)")) && read(&ff("Pressure drop", "$Pressure")));
        assert!(!read(&ff("U_inf", "1")) && !read(&ff("Pressure", "1")), "a field function is read with a $");
        let number = |name: &str| parameter(name, Ok(1.5), "m/s");
        assert!(read(&number("U_inf")));
        assert!(!read(&number("U")) && !read(&number("inf")), "part of another name");
    }

    /// A unit written on a field function is checked against the one its expression gives.
    #[test]
    fn a_written_unit_of_another_kind_or_size_is_named() {
        let note = |w: &str, g: Option<&str>| unit_note(w, g).map(|(m, fix)| format!("{m} | {fix}"));
        assert_eq!(note("N", Some("Pa")).as_deref(), Some("written in N, the expression gives Pa | Pa"));
        assert_eq!(note("kPa", Some("Pa")).as_deref(), Some("written in kPa, the expression gives Pa (1 kPa = 1000 Pa) | Pa"));
        assert_eq!(note("m/s", Some("")).as_deref(), Some("written in m/s, the expression gives no unit | "));
        // the same unit, written another way, or one that is not known: nothing to say
        assert_eq!(note("Pa", Some("Pa")), None);
        assert_eq!(note("N/m²", Some("Pa")), None);
        assert_eq!(note("kg/m³", Some("kg/m^3")), None);
        assert_eq!(note("Pa", None), None);
        assert_eq!(note("", Some("Pa")), None);
        assert_eq!(note("dB", Some("Pa")), None);
        // the evaluator says it where the function is listed, also of one reading a parameter
        let s = set();
        let mut f = vec![ff("Force", "$Pressure * 2 - p_inf"), ff("Fine", "$Pressure"), parameter("p_inf", Ok(1.0), "Pa")];
        f[0].unit = "N".into();
        f[1].unit = "Pa".into();
        let ev = Evaluator::new(&s, &f);
        assert_eq!(ev.unit_note("Force"), None, "a product may convert the unit");
        f[0].expression = "$Pressure - p_inf".into();
        let ev = Evaluator::new(&s, &f);
        assert_eq!(ev.unit_note("Force").map(|(_, fix)| fix.as_str()), Some("Pa"));
        assert!(ev.info("Force").unwrap().description.ends_with("(written in N, the expression gives Pa)"));
        assert_eq!((ev.unit_note("Fine"), ev.info("Force").unwrap().error.as_deref()), (None, None), "a note, no error");
    }

    #[test]
    fn units_pass_through_where_they_follow_simply() {
        let cat = catalog();
        let unit = |e: &str| Expression::parse(e).unwrap().unit(&cat);
        assert_eq!(unit("$Velocity[0]").as_deref(), Some("m/s"));
        assert_eq!(unit("mag($Velocity) - U_ref").as_deref(), Some("m/s"));
        assert_eq!(unit("max(-$Pressure, 0, p_ref)").as_deref(), Some("Pa"));
        assert_eq!(unit("x > 0 ? $Pressure : 0").as_deref(), Some("Pa"));
        assert_eq!(unit("[$Velocity[0], 0, 0]").as_deref(), Some("m/s"));
        assert_eq!(unit("($Pressure - p_ref) / p_ref").as_deref(), Some(""));
        assert_eq!(unit("2 * ${Pressure coefficient} ^ 2").as_deref(), Some(""));
        assert_eq!(unit("grad($Pressure)").as_deref(), Some("Pa/m"));
        assert_eq!(unit("tr(grad($Velocity))").as_deref(), Some("1/s"));
        assert_eq!(unit("${Q-criterion}").as_deref(), Some("1/s²"));
        assert_eq!(unit("sin(x / L_ref) + (t > 1)").as_deref(), Some(""));
        // a number may convert the unit: Pa to kPa, K to °C, m/s to km/h
        assert_eq!(unit("$Pressure / 1000"), None);
        assert_eq!(unit("$Pressure + 101325"), None);
        assert_eq!(unit("3.6 * $Velocity[0]"), None);
        // products and powers of values with a unit, and sums of unalike ones
        assert_eq!(unit("$Pressure * $Velocity[0]"), None);
        assert_eq!(unit("dot($Velocity, $Velocity)"), None);
        assert_eq!(unit("$Velocity[0] ^ 2"), None);
        assert_eq!(unit("sqrt($Pressure)"), None);
        assert_eq!(unit("$Pressure + x"), None);
        assert_eq!(per_metre("m²/s"), "m/s");
        assert_eq!(per_metre("m³"), "m²");
        assert_eq!(per_metre("m"), "");
        assert_eq!(per_metre(""), "1/m");
        assert_eq!(per_metre("Pa"), "Pa/m");
        // a field function without a unit gets the one that follows; one written on it wins
        let s = set();
        let mut f = vec![ff("Ux", "$Velocity[0]"), ff("Slip", "$Ux - U_ref"), ff("kPa", "$Pressure / 1000"), ff("Odd", "$Pressure * x"), ff("Mine", "$Pressure / 1e5")];
        f[4].unit = "bar".into();
        f.push(ff("Mine again", "abs($Mine)"));
        f.push(ff("kPa again", "abs($kPa)"));
        let ev = Evaluator::new(&s, &f);
        let units: Vec<String> = f.iter().map(|f| ev.unit(&f.name)).collect();
        assert_eq!(units, ["m/s", "m/s", "", "", "bar", "bar", ""]);
        assert_eq!(ev.field(0, "Slip").unwrap().unit, "m/s");
        assert_eq!(ev.field(0, "Mine").unwrap().unit, "bar");
        // in what the user types: a field function without a unit is not known
        let cat = ev.catalog();
        assert_eq!(Expression::parse("abs($Slip)").unwrap().unit(&cat).as_deref(), Some("m/s"));
        assert_eq!(Expression::parse("grad($kPa)").unwrap().unit(&cat), None);
        assert_eq!(ev.gradient(0, "kPa").unwrap().unit, "");
        assert_eq!(ev.gradient(0, "Slip").unwrap().unit, "1/s");
    }

    #[test]
    fn help_lists_every_function_and_variable() {
        let cat = catalog();
        for f in FUNCTIONS {
            assert!(Func::from_name(f.name).is_some(), "{}", f.name);
            assert!(f.usage.starts_with(f.name) && !f.description.is_empty());
        }
        for v in VARIABLES {
            assert_eq!(check(v.name, &cat), Ok(FieldKind::Scalar), "{}", v.name);
        }
        assert_eq!(reference("Pressure"), "$Pressure");
        assert_eq!(reference("Q-criterion"), "${Q-criterion}");
        assert_eq!(suggest("presure", &["Velocity", "Pressure"]), Some("Pressure"));
        assert_eq!(suggest("VELOCITY", &["Velocity"]), Some("Velocity"));
        assert_eq!(suggest("Q", &["Q-criterion", "Qx"]), Some("Q-criterion"));
        assert_eq!(suggest("Banana", &["Velocity", "Pressure"]), None);
        let fields = ["Velocity", "Wall", "Wall shear stress", "Pressure", "Pressure coefficient"];
        assert_eq!(suggest("velocity magnitude", &fields), Some("Velocity"));
        assert_eq!(suggest("wall shear stress x", &fields), Some("Wall shear stress"));
        assert_eq!(suggest("pressure coeficient", &fields), Some("Pressure coefficient"));
        assert_eq!(suggest("Pressures", &["Velocity", "Temperature"]), None);
    }

    #[test]
    fn big_zones_are_evaluated_in_parallel_with_the_same_results() {
        let s = solution(block([30, 25, 24], 0.2, CellShape::Hex), &|r| [r[1] * r[2], -r[0], r[0] * r[1]], &|r| r[0] + r[1] * r[1]);
        assert!(s.zones[0].n_cells() >= PARALLEL);
        let v = eval_on(&s, "$Pressure > 0.5 ? mag(cross($Velocity, [1, 0, 0])) : -dot($Velocity, $Velocity)");
        for (c, got) in v.iter().enumerate() {
            let r = s.zones[0].mesh.cell_centre(c);
            let u = [r[1] * r[2], -r[0], r[0] * r[1]];
            let want = if r[0] + r[1] * r[1] > 0.5 { (u[2] * u[2] + u[1] * u[1]).sqrt() } else { -(u[0] * u[0] + u[1] * u[1] + u[2] * u[2]) };
            assert!(near(*got, want), "cell {c}");
        }
    }

    fn cyl(name: &str, origin: [f64; 3]) -> Frame {
        Frame { kind: fluidcraft_case::setup::FrameKind::Cylindrical, origin, ..Frame { name: name.into(), ..Frame::lab() } }
    }

    /// The cell centres, 3 per cell.
    fn centres_of(s: &FieldSet) -> Vec<f64> {
        let (x, y, z) = (eval_on(s, "x"), eval_on(s, "y"), eval_on(s, "z"));
        (0..x.len()).flat_map(|i| [x[i], y[i], z[i]]).collect()
    }

    fn eval_in(set: &FieldSet, frames: &[Frame], expr: &str) -> Vec<f64> {
        let mut f = vec![ff("f", expr)];
        f.extend(frames.iter().map(frame));
        let ev = Evaluator::new(set, &f);
        if let Some(e) = &ev.info("f").unwrap().error {
            panic!("{expr}: {e}");
        }
        ev.field(0, "f").unwrap().values.to_vec()
    }

    #[test]
    fn radius_and_angle_about_the_lab_z_axis() {
        let s = set();
        let centres = centres_of(&s);
        let r = eval_on(&s, "r");
        let t = eval_on(&s, "theta");
        for (c, (r, t)) in centres.chunks(3).zip(r.iter().zip(&t)) {
            assert!(near(*r, c[0].hypot(c[1])));
            assert!(near(*t, c[1].atan2(c[0])));
        }
    }

    #[test]
    fn components_about_a_cylindrical_frame() {
        let s = set();
        let centres = centres_of(&s);
        let frames = [cyl("Propeller", [0.0; 3])];
        let radial = eval_in(&s, &frames, "radial($Velocity, \"Propeller\")");
        let tangential = eval_in(&s, &frames, "tangential($Velocity, \"Propeller\")");
        let axial = eval_in(&s, &frames, "axial($Velocity, \"Propeller\")");
        let lab = eval_on(&s, "radial($Velocity)");
        for (i, c) in centres.chunks(3).enumerate() {
            let rr = c[0].hypot(c[1]);
            assert!(near(radial[i], 3.0 * c[0] * c[1] / rr), "{i}");
            assert!(near(tangential[i], (2.0 * c[0] * c[0] - c[1] * c[1]) / rr), "{i}");
            assert!(near(axial[i], 3.0));
            assert!(near(lab[i], radial[i]), "no frame is the lab Z axis");
        }
    }

    #[test]
    fn a_frame_moved_and_turned_reads_its_own_axes() {
        let s = set();
        let centres = centres_of(&s);
        // origin at (1, 0, 0), X axis along +Y, Z axis along +Z: its x is the lab y, its y is the lab −x
        let f = Frame { origin: [1.0, 0.0, 0.0], x: [0.0, 1.0, 0.0], ..Frame::lab() };
        let f = Frame { name: "Turned".into(), ..f };
        let v = eval_in(&s, std::slice::from_ref(&f), "in_frame($Velocity, \"Turned\")");
        let r = eval_in(&s, &[f], "r_in(\"Turned\")");
        for (i, c) in centres.chunks(3).enumerate() {
            // lab velocity (y, 2x, 3): along the lab y it is 2x, along the lab −x it is −y
            assert!(near(v[3 * i], 2.0 * c[0]));
            assert!(near(v[3 * i + 1], -c[1]));
            assert!(near(v[3 * i + 2], 3.0));
            assert!(near(r[i], (c[0] - 1.0).hypot(c[1])));
        }
    }

    #[test]
    fn pickers_list_the_components_in_each_frame() {
        let s = set();
        let mut cart = Frame::lab();
        cart.name = "Hull".into();
        let mut f = vec![];
        f.extend([cyl("Propeller", [0.0; 3]), cart].iter().map(frame));
        let ev = Evaluator::new(&s, &f);
        let names: Vec<String> = ev.catalog().into_iter().map(|i| i.name).collect();
        for n in ["Velocity: radial in Propeller", "Velocity: tangential in Propeller", "Velocity: axial in Propeller", "Velocity: X in Hull", "Velocity: Z in Hull"] {
            assert!(names.iter().any(|x| x == n), "{n} in {names:?}");
        }
        assert_eq!(ev.info("Velocity: radial in Propeller").unwrap().unit, "m/s");
        let z = ev.field(0, "Velocity: Z in Hull").unwrap();
        assert!(z.values.iter().all(|v| near(*v, 3.0)));
        assert!(Evaluator::new(&s, &[]).catalog().iter().all(|i| !i.name.contains(" in ")), "no frames, none offered");
    }

    #[test]
    fn a_missing_frame_is_named() {
        let e = check("radial($Velocity, \"Nowhere\")", &Evaluator::new(&set(), &[]).catalog()).unwrap_err();
        assert!(e.message.contains("no frame called \"Nowhere\""), "{e}");
        let e = Expression::parse("radial($Velocity, 2)").unwrap_err();
        assert!(e.message.contains("double quotes"), "{e}");
    }
}
