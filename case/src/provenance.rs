// SPDX-License-Identifier: AGPL-3.0-or-later
//! Where a tree object came from. Templates build whole trees; when a template's inputs change,
//! only objects still marked [`Provenance::Template`] are rebuilt, and objects the user changed
//! are listed as conflicts instead of being overwritten.

use serde::{Deserialize, Serialize};

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize, Default)]
#[serde(rename_all = "snake_case", tag = "kind")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum Provenance {
    /// Made by a template and not touched since.
    Template { template: String },
    /// Made by a template, then changed by the user.
    UserModified { template: String },
    /// Made by the user.
    #[default]
    User,
}

impl Provenance {
    pub fn template(name: &str) -> Provenance {
        Provenance::Template { template: name.to_string() }
    }

    /// Record a user change: template objects become user-modified.
    pub fn touch(&mut self) {
        if let Provenance::Template { template } = self {
            *self = Provenance::UserModified { template: std::mem::take(template) };
        }
    }

    /// True if a template may rebuild the object without asking.
    pub fn rebuildable(&self) -> bool {
        matches!(self, Provenance::Template { .. })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn touch() {
        let mut p = Provenance::template("Wind tunnel");
        assert!(p.rebuildable());
        p.touch();
        assert_eq!(p, Provenance::UserModified { template: "Wind tunnel".into() });
        assert!(!p.rebuildable());
        let mut u = Provenance::User;
        u.touch();
        assert_eq!(u, Provenance::User);
        assert_eq!(serde_json::to_string(&Provenance::template("T")).unwrap(), r#"{"kind":"template","template":"T"}"#);
    }
}
