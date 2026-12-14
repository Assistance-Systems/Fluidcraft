// SPDX-License-Identifier: AGPL-3.0-or-later
//! Explainable automatic values.
//!
//! FluidCraft picks numerics for the user (cell size, time step, relaxation, layers), but never
//! as a black box: every such value is a [`Resolved`] that says whether it is automatic, which
//! rule made it, the formula in plain words and the inputs it used. The user can override a
//! value, which locks it, and reset it to automatic again. "Why is Δt 3e-5?" is answered by
//! [`Resolved::explain`].
//!
//! In a case file a resolved value may be written as a bare value (`dt = 0.01`), which reads
//! as a locked user value, or in full (`dt = { value = 0.01, source = "user", locked = true }`).

use crate::issue::NodePath;
use serde::{Deserialize, Deserializer, Serialize};
use std::fmt::Display;

/// One input an automatic rule used, with where it lives in the case tree.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct Input {
    /// Plain name, e.g. "inlet speed".
    pub name: String,
    /// The value as shown to the user, with unit, e.g. "12 m/s".
    pub value: String,
    /// The tree node that holds the input, so a front end can jump to it.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub node: Option<NodePath>,
}

impl Input {
    pub fn new(name: impl Into<String>, value: impl Display) -> Input {
        Input { name: name.into(), value: value.to_string(), node: None }
    }

    pub fn at(mut self, node: impl Into<NodePath>) -> Input {
        self.node = Some(node.into());
        self
    }
}

/// Where a value came from.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case", tag = "kind")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum Source {
    /// Chosen by FluidCraft.
    Auto {
        /// Stable id of the rule, e.g. "dt.cfl", for help pages and the glossary.
        rule: String,
        /// The rule in plain words, e.g. "Δt = CFL · cell size / speed".
        formula: String,
        inputs: Vec<Input>,
    },
    /// Typed or picked by the user (or an agent acting for them).
    User,
}

/// A value with its origin. `locked` values are kept when automatic rules run again.
#[derive(Clone, Debug, PartialEq, Serialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct Resolved<T> {
    pub value: T,
    pub source: Source,
    pub locked: bool,
}

impl<T> Resolved<T> {
    /// A value chosen by `rule`.
    pub fn auto(value: T, rule: impl Into<String>, formula: impl Into<String>, inputs: Vec<Input>) -> Resolved<T> {
        Resolved { value, source: Source::Auto { rule: rule.into(), formula: formula.into(), inputs }, locked: false }
    }

    /// A value the user set. User values are locked.
    pub fn user(value: T) -> Resolved<T> {
        Resolved { value, source: Source::User, locked: true }
    }

    pub fn is_auto(&self) -> bool {
        matches!(self.source, Source::Auto { .. })
    }

    /// Override with a user value; the value is then locked.
    pub fn set(&mut self, value: T) {
        self.value = value;
        self.source = Source::User;
        self.locked = true;
    }

    /// Unlock so the next [`Resolved::refresh`] replaces the value with the automatic one.
    pub fn reset_to_auto(&mut self) {
        self.locked = false;
    }

    /// Take a freshly computed automatic value unless this one is locked. Returns true when
    /// the value was replaced.
    pub fn refresh(&mut self, auto: Resolved<T>) -> bool {
        if self.locked {
            return false;
        }
        *self = Resolved { locked: false, ..auto };
        true
    }
}

impl<T: Display> Resolved<T> {
    /// Plain-language answer to "why is this value what it is?".
    pub fn explain(&self, name: &str) -> String {
        match &self.source {
            Source::User => format!("{name} = {} was set by you and is locked; reset it to let FluidCraft choose.", self.value),
            Source::Auto { formula, inputs, .. } => {
                let mut s = format!("{name} = {} is automatic: {formula}", self.value);
                if !inputs.is_empty() {
                    let list: Vec<String> = inputs.iter().map(|i| format!("{} = {}", i.name, i.value)).collect();
                    s.push_str(&format!(", with {}", list.join(", ")));
                }
                s.push('.');
                if self.locked {
                    s.push_str(" It is locked, so it will not follow changes to these inputs.");
                }
                s
            }
        }
    }
}

impl<T: Default> Default for Resolved<T> {
    fn default() -> Self {
        Resolved { value: T::default(), source: Source::Auto { rule: "default".into(), formula: "built-in default".into(), inputs: vec![] }, locked: false }
    }
}

impl<'de, T: Deserialize<'de>> Deserialize<'de> for Resolved<T> {
    fn deserialize<D: Deserializer<'de>>(d: D) -> Result<Self, D::Error> {
        #[derive(Deserialize)]
        struct Full<T> {
            value: T,
            source: Source,
            #[serde(default)]
            locked: Option<bool>,
        }
        #[derive(Deserialize)]
        #[serde(untagged)]
        enum Form<T> {
            Full(Full<T>),
            Bare(T),
        }
        Ok(match Form::<T>::deserialize(d)? {
            Form::Full(f) => {
                let locked = f.locked.unwrap_or(matches!(f.source, Source::User));
                Resolved { value: f.value, source: f.source, locked }
            }
            Form::Bare(v) => Resolved::user(v),
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn dt() -> Resolved<f64> {
        Resolved::auto(
            3e-5,
            "dt.cfl",
            "Δt = CFL · cell size / speed",
            vec![Input::new("CFL", 0.5), Input::new("cell size", "0.6 mm").at("mesh/automated"), Input::new("speed", "10 m/s")],
        )
    }

    #[test]
    fn override_lock_reset() {
        let mut v = dt();
        assert!(v.is_auto() && !v.locked);
        assert!(v.explain("Δt").contains("cell size = 0.6 mm"));
        v.set(1e-4);
        assert!(v.locked && !v.is_auto());
        assert!(!v.refresh(dt()), "locked values survive a refresh");
        assert_eq!(v.value, 1e-4);
        assert!(v.explain("Δt").contains("set by you"));
        v.reset_to_auto();
        assert!(v.refresh(dt()));
        assert_eq!(v.value, 3e-5);
        assert!(v.is_auto());
    }

    #[test]
    fn serde_forms() {
        let v = dt();
        let j = serde_json::to_string(&v).unwrap();
        let back: Resolved<f64> = serde_json::from_str(&j).unwrap();
        assert_eq!(back, v);
        // a bare value is a locked user value
        let b: Resolved<f64> = serde_json::from_str("0.01").unwrap();
        assert_eq!(b, Resolved::user(0.01));
        let u: Resolved<f64> = serde_json::from_str(r#"{"value": 2.0, "source": {"kind": "user"}}"#).unwrap();
        assert!(u.locked);
    }
}
