// SPDX-License-Identifier: AGPL-3.0-or-later
//! An expression as plain arithmetic: its parameters are filled in and its units left out, which are
//! checked once before ([`Values::function`](super::Values::function)). The solver works it out at
//! every face of a surface in every time step.

use super::{compare, holds, Expr, Node};

/// An expression to work out for many values of its variables.
#[derive(Clone, Debug)]
pub enum Fast {
    Number(f64),
    /// A variable, by its place among those the expression was read with.
    Variable(usize),
    Not(Box<Fast>),
    /// `+ - * / ^`, the comparisons `< ≤ > ≥ = ≠`, `&` (and) and `|` (or).
    Two(char, Box<[Fast; 2]>),
    /// A whole power.
    Whole(Box<Fast>, i32),
    /// The condition, the value where it holds and the one where it does not.
    Choice(Box<[Fast; 3]>),
    One(fn(f64) -> f64, Box<Fast>),
    /// A function of two values, or of the first two, then of that and the third, and so on.
    Many(fn(f64, f64) -> f64, Vec<Fast>),
}

/// The least of two values, and no number when one of them is none.
fn least(a: f64, b: f64) -> f64 {
    if a.is_nan() || b.is_nan() { f64::NAN } else { a.min(b) }
}

fn most(a: f64, b: f64) -> f64 {
    if a.is_nan() || b.is_nan() { f64::NAN } else { a.max(b) }
}

fn number(c: Option<bool>) -> f64 {
    c.map_or(f64::NAN, |c| if c { 1.0 } else { 0.0 })
}

impl Fast {
    /// The value for the variables' values `v`, all in SI units. NaN or infinite where the expression
    /// has none (a division by 0, the root of a negative number).
    pub fn at(&self, v: &[f64]) -> f64 {
        match self {
            Fast::Number(x) => *x,
            Fast::Variable(i) => v[*i],
            Fast::Not(x) => number(holds(x.at(v)).map(|c| !c)),
            Fast::Two(op @ ('&' | '|'), of) => {
                let decides = *op == '|';
                match holds(of[0].at(v)) {
                    Some(a) if a == decides => number(Some(a)),
                    a => {
                        let b = holds(of[1].at(v));
                        number(if b == Some(decides) { b } else { a.and(b) })
                    }
                }
            }
            Fast::Two(op, of) => {
                let (x, y) = (of[0].at(v), of[1].at(v));
                match op {
                    '+' => x + y,
                    '-' => x - y,
                    '*' => x * y,
                    '/' => x / y,
                    '^' => x.powf(y),
                    _ => number((!x.is_nan() && !y.is_nan()).then(|| compare(*op, x, y))),
                }
            }
            Fast::Whole(x, n) => x.at(v).powi(*n),
            Fast::Choice(of) => match holds(of[0].at(v)) {
                Some(true) => of[1].at(v),
                Some(false) => of[2].at(v),
                None => f64::NAN,
            },
            Fast::One(f, x) => f(x.at(v)),
            Fast::Many(f, xs) => xs.iter().map(|x| x.at(v)).reduce(f).unwrap_or(f64::NAN),
        }
    }

    /// What it is made of.
    fn parts(&self) -> &[Fast] {
        match self {
            Fast::Number(_) | Fast::Variable(_) => &[],
            Fast::Not(x) | Fast::Whole(x, _) | Fast::One(_, x) => std::slice::from_ref(&**x),
            Fast::Two(_, of) => &of[..],
            Fast::Choice(of) => &of[..],
            Fast::Many(_, xs) => xs,
        }
    }

    /// Whether the value depends on variable `i`.
    pub fn uses(&self, i: usize) -> bool {
        matches!(self, Fast::Variable(k) if *k == i) || self.parts().iter().any(|p| p.uses(i))
    }

    /// Itself, or its value when it is made of numbers alone.
    fn folded(self) -> Fast {
        match &self {
            Fast::Choice(of) => match of[0] {
                Fast::Number(c) => holds(c).map_or(Fast::Number(f64::NAN), |c| of[if c { 1 } else { 2 }].clone()),
                _ => self,
            },
            // a side that decides alone
            Fast::Two(op @ ('&' | '|'), of) if of.iter().any(|x| matches!(x, Fast::Number(c) if holds(*c) == Some(*op == '|'))) => Fast::Number(number(Some(*op == '|'))),
            Fast::Variable(_) => self,
            _ if self.parts().iter().all(|p| matches!(p, Fast::Number(_))) => Fast::Number(self.at(&[])),
            _ => self,
        }
    }
}

impl Expr {
    /// The expression as arithmetic on its variables, with `parameter` giving each parameter's value
    /// in SI units. A variable whose value is `known` is that number; NaN is one that is not.
    pub fn fast(&self, parameter: &dyn Fn(&str) -> f64, known: &[f64]) -> Fast {
        let of = |e: &Expr| e.fast(parameter, known);
        let boxed = |e: &Expr| Box::new(e.fast(parameter, known));
        let made = match &self.node {
            Node::Num { q, .. } => Fast::Number(q.si),
            Node::Const(v) => Fast::Number(*v),
            Node::Ref { name, .. } => Fast::Number(parameter(name)),
            Node::Var(i) if known.get(*i).is_some_and(|v| !v.is_nan()) => Fast::Number(known[*i]),
            Node::Var(i) => Fast::Variable(*i),
            Node::Neg(x) => Fast::One(|x| -x, boxed(x)),
            Node::Not(x) => Fast::Not(boxed(x)),
            Node::Bin { op: '^', l, r, .. } => power(of(l), of(r)),
            Node::Bin { op, l, r, .. } => Fast::Two(*op, Box::new([of(l), of(r)])),
            Node::Choice { of: parts, .. } => Fast::Choice(Box::new([of(&parts[0]), of(&parts[1]), of(&parts[2])])),
            Node::Call { name, args } => match *name {
                "min" => Fast::Many(least, args.iter().map(of).collect()),
                "max" => Fast::Many(most, args.iter().map(of).collect()),
                "atan2" => Fast::Many(f64::atan2, args.iter().map(of).collect()),
                "pow" => power(of(&args[0]), of(&args[1])),
                f => Fast::One(one(f), boxed(&args[0])),
            },
        };
        made.folded()
    }
}

fn power(x: Fast, y: Fast) -> Fast {
    match y {
        Fast::Number(n) if n.fract() == 0.0 && n.abs() <= 64.0 => Fast::Whole(Box::new(x), n as i32),
        y => Fast::Two('^', Box::new([x, y])),
    }
}

/// The function of one value called `name`.
fn one(name: &str) -> fn(f64) -> f64 {
    match name {
        "sin" => f64::sin,
        "cos" => f64::cos,
        "tan" => f64::tan,
        "asin" => f64::asin,
        "acos" => f64::acos,
        "atan" => f64::atan,
        "sqrt" => f64::sqrt,
        "exp" => f64::exp,
        "ln" => f64::ln,
        "log10" => f64::log10,
        "abs" => f64::abs,
        "floor" => f64::floor,
        "ceil" => f64::ceil,
        "round" => f64::round,
        _ => unreachable!("every function of one value has its arithmetic"),
    }
}
