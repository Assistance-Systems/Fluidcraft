// SPDX-License-Identifier: AGPL-3.0-or-later
//! Problems with a case, in plain language, each pointing at a tree node and, where possible,
//! carrying a fix that is itself a command. `case.check` and every preflight rule return these.

use serde::{Deserialize, Serialize};
use serde_json::Value;
use std::fmt;

/// A stable path to a node in the simulation tree, e.g. `reports/Drag force` or
/// `physics/fluid`. Segments are separated by `/`; names keep their spaces.
#[derive(Clone, Debug, PartialEq, Eq, Hash, PartialOrd, Ord, Serialize, Deserialize, Default)]
#[serde(transparent)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct NodePath(pub String);

impl NodePath {
    pub fn new(segments: &[&str]) -> NodePath {
        NodePath(segments.join("/"))
    }

    pub fn segments(&self) -> impl Iterator<Item = &str> {
        self.0.split('/').filter(|s| !s.is_empty())
    }

    pub fn child(&self, name: &str) -> NodePath {
        if self.0.is_empty() {
            NodePath(name.to_string())
        } else {
            NodePath(format!("{}/{name}", self.0))
        }
    }

    pub fn parent(&self) -> Option<NodePath> {
        self.0.rsplit_once('/').map(|(p, _)| NodePath(p.to_string()))
    }

    /// True if `self` is `other` or lies below it.
    pub fn starts_with(&self, other: &NodePath) -> bool {
        self.0 == other.0 || self.0.starts_with(&format!("{}/", other.0))
    }
}

impl From<&str> for NodePath {
    fn from(s: &str) -> NodePath {
        NodePath(s.to_string())
    }
}

impl From<String> for NodePath {
    fn from(s: String) -> NodePath {
        NodePath(s)
    }
}

impl fmt::Display for NodePath {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(&self.0)
    }
}

/// How bad an issue is. Errors block a run; warnings and hints do not.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum Severity {
    /// A tip; the node stays green.
    Info,
    /// The run works but may surprise you; the node turns yellow.
    Warning,
    /// The case cannot run; the node turns red.
    Error,
}

/// A one-click fix: a label for the button and the command that does it.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct Fix {
    /// What the button says, e.g. "Add a time limit of 2 s".
    pub label: String,
    /// Command id on the command layer, e.g. "stopping.add".
    pub command: String,
    /// The command's parameters.
    #[serde(default)]
    pub params: Value,
}

/// One problem found by a check.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct Issue {
    pub severity: Severity,
    /// The node the problem belongs to (it is shown red or yellow there).
    pub node: NodePath,
    /// What is wrong and what to do, in plain words.
    pub message: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub fix: Option<Fix>,
    /// Stable id of the rule that raised it, e.g. "stopping.none", for help and the glossary.
    #[serde(default, skip_serializing_if = "String::is_empty")]
    pub rule: String,
    /// Where in space the problem is (m), so the GUI can show it in 3D: a bad cell, an orphan
    /// overset cell, the point where a surface leaks.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub location: Option<[f64; 3]>,
    /// Advice in plain words when there is no one-click fix (or in addition to it), e.g.
    /// "check the CG against the hull drawing".
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub hint: Option<String>,
}

impl Issue {
    pub fn new(severity: Severity, node: impl Into<NodePath>, message: impl Into<String>) -> Issue {
        Issue { severity, node: node.into(), message: message.into(), fix: None, rule: String::new(), location: None, hint: None }
    }

    pub fn error(node: impl Into<NodePath>, message: impl Into<String>) -> Issue {
        Issue::new(Severity::Error, node, message)
    }

    pub fn warning(node: impl Into<NodePath>, message: impl Into<String>) -> Issue {
        Issue::new(Severity::Warning, node, message)
    }

    pub fn info(node: impl Into<NodePath>, message: impl Into<String>) -> Issue {
        Issue::new(Severity::Info, node, message)
    }

    pub fn rule(mut self, id: impl Into<String>) -> Issue {
        self.rule = id.into();
        self
    }

    pub fn fix(mut self, label: impl Into<String>, command: impl Into<String>, params: Value) -> Issue {
        self.fix = Some(Fix { label: label.into(), command: command.into(), params });
        self
    }

    /// Add advice in plain words.
    pub fn hint(mut self, text: impl Into<String>) -> Issue {
        self.hint = Some(text.into());
        self
    }

    /// Place the issue at a point in space (m).
    pub fn at(mut self, p: [f64; 3]) -> Issue {
        self.location = Some(p);
        self
    }

    pub fn is_error(&self) -> bool {
        self.severity == Severity::Error
    }

    /// The worst severity among `issues` at `node` or below it, for the tree's status colour.
    /// `None` means no issues (green).
    pub fn status(issues: &[Issue], node: &NodePath) -> Option<Severity> {
        issues.iter().filter(|i| i.node.starts_with(node)).map(|i| i.severity).max()
    }

    /// True if any issue blocks a run.
    pub fn blocks_run(issues: &[Issue]) -> bool {
        issues.iter().any(Issue::is_error)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use serde_json::json;

    #[test]
    fn paths_and_status() {
        let p = NodePath::new(&["reports", "Drag force"]);
        assert_eq!(p.0, "reports/Drag force");
        assert_eq!(p.parent().unwrap().0, "reports");
        assert_eq!(NodePath::default().child("mesh").0, "mesh");
        assert!(p.starts_with(&"reports".into()));
        assert!(!NodePath::from("reportsx").starts_with(&"reports".into()));
        let issues = vec![
            Issue::warning("stopping", "no stopping criterion is enabled").rule("stopping.none").fix(
                "Add a 2 s time limit",
                "stopping.add",
                json!({"criterion": {"physical_time": {"seconds": 2.0}}}),
            ),
            Issue::error("stopping/Asymptotic", "watches a report that does not exist"),
            Issue::info("mesh", "tip").at([1.0, 2.0, 3.0]).hint("refine near the bow"),
        ];
        assert_eq!(Issue::status(&issues, &"stopping".into()), Some(Severity::Error));
        assert_eq!(Issue::status(&issues, &"mesh".into()), Some(Severity::Info));
        assert_eq!(Issue::status(&issues, &"scenes".into()), None);
        assert!(Issue::blocks_run(&issues));
        let j = serde_json::to_value(&issues[0]).unwrap();
        assert_eq!(j["severity"], "warning");
        assert_eq!(j["fix"]["command"], "stopping.add");
        assert_eq!(serde_json::from_value::<Issue>(j).unwrap(), issues[0]);
        let j = serde_json::to_value(&issues[2]).unwrap();
        assert_eq!(j["location"], serde_json::json!([1.0, 2.0, 3.0]));
        assert_eq!(j["hint"], "refine near the bow");
    }
}
