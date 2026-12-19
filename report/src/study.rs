// SPDX-License-Identifier: AGPL-3.0-or-later
//! Parameter studies from a table: no scripting. The user names the inputs to vary and their
//! values; [`design`] lays out the variants (every combination, or one input at a time around
//! a base case); [`envelope`] finds, for every goal, the worst variant and the variant that
//! governs the design (the load-case matrix of the lifeboat track is one such study).

use crate::html::{self, esc, num};
use crate::model::{Lang, Plot, Series};
use crate::text::t;
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;

/// Most variants one study may have; more is almost always a typing mistake.
pub const MAX_VARIANTS: usize = 2000;

/// An input that the study varies.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct Parameter {
    /// The setting it changes, as the command layer names it (for example `speed`).
    pub key: String,
    /// Name to show; the key when empty.
    #[serde(default)]
    pub label: String,
    #[serde(default)]
    pub unit: String,
    pub values: Values,
}

impl Parameter {
    pub fn label(&self) -> &str {
        if self.label.is_empty() {
            &self.key
        } else {
            &self.label
        }
    }
}

/// The values of a parameter: a list, or evenly spaced steps from `from` to `to`.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(untagged)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum Values {
    List(Vec<f64>),
    /// `count` values from `from` to `to`, both included.
    Range {
        from: f64,
        to: f64,
        count: usize,
    },
}

impl Values {
    pub fn expand(&self) -> Result<Vec<f64>, String> {
        let v = match self {
            Values::List(v) => v.clone(),
            Values::Range { from, to, count } => match count {
                0 => vec![],
                1 => vec![*from],
                n => (0..*n).map(|i| from + (to - from) * i as f64 / (*n - 1) as f64).collect(),
            },
        };
        if v.is_empty() {
            return Err("a parameter needs at least one value".into());
        }
        if let Some(x) = v.iter().find(|x| !x.is_finite()) {
            return Err(format!("value {x} is not a number"));
        }
        Ok(v)
    }
}

/// How the variants are laid out.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum Design {
    /// Every combination of the values (a full matrix).
    #[default]
    Full,
    /// A base case (the middle value of every parameter), then each parameter through its
    /// values with the others at base. Few runs; shows each input's effect alone.
    OneAtATime,
}

/// One row of the design table.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Variant {
    /// "V01", "V02", …
    pub id: String,
    /// One value per parameter, in the parameters' order.
    pub values: Vec<f64>,
}

impl Variant {
    /// The variant's settings as `{key: value}`, the form the command layer's `case.set` takes.
    pub fn settings(&self, params: &[Parameter]) -> serde_json::Map<String, serde_json::Value> {
        // whole numbers as integers, so integer settings (cells) take them
        let j = |v: f64| if v.fract() == 0.0 && v.abs() < 1e15 { serde_json::json!(v as i64) } else { serde_json::json!(v) };
        params.iter().zip(&self.values).map(|(p, v)| (p.key.clone(), j(*v))).collect()
    }
}

/// The design table: the variants to run.
pub fn design(params: &[Parameter], d: Design) -> Result<Vec<Variant>, String> {
    if params.is_empty() {
        return Err("a study needs at least one parameter".into());
    }
    let mut seen = vec![];
    for p in params {
        if seen.contains(&&p.key) {
            return Err(format!("parameter `{}` is given twice", p.key));
        }
        seen.push(&p.key);
    }
    let vals: Vec<Vec<f64>> = params.iter().map(|p| p.values.expand().map_err(|e| format!("{}: {e}", p.label()))).collect::<Result<_, _>>()?;
    let rows: Vec<Vec<f64>> = match d {
        Design::Full => {
            let n = vals.iter().try_fold(1usize, |a, v| a.checked_mul(v.len())).unwrap_or(usize::MAX);
            if n > MAX_VARIANTS {
                return Err(format!("{n} variants is more than the {MAX_VARIANTS} a study may have: use fewer values, or the one-at-a-time design"));
            }
            let mut rows = vec![vec![]];
            for v in &vals {
                rows = rows.into_iter().flat_map(|r| v.iter().map(move |x| [r.clone(), vec![*x]].concat())).collect();
            }
            rows
        }
        Design::OneAtATime => {
            let base: Vec<f64> = vals.iter().map(|v| v[(v.len() - 1) / 2]).collect();
            let mut rows = vec![base.clone()];
            for (i, v) in vals.iter().enumerate() {
                for x in v {
                    let mut r = base.clone();
                    r[i] = *x;
                    if !rows.contains(&r) {
                        rows.push(r);
                    }
                }
            }
            rows
        }
    };
    let w = rows.len().to_string().len().max(2);
    Ok(rows.into_iter().enumerate().map(|(i, values)| Variant { id: format!("V{:0w$}", i + 1), values }).collect())
}

/// Which end of a goal is the bad one.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum Worst {
    /// Largest value is worst (drag, peak pressure).
    #[default]
    Max,
    /// Smallest value is worst (clearance, lift on a wing).
    Min,
    /// Largest magnitude is worst (accelerations of either sign).
    AbsMax,
}

impl Worst {
    fn worse(self, a: f64, b: f64) -> bool {
        match self {
            Worst::Max => a > b,
            Worst::Min => a < b,
            Worst::AbsMax => a.abs() > b.abs(),
        }
    }
}

/// What came out of one variant.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct Outcome {
    pub id: String,
    /// "finished", "stopped", "failed", "running", "queued".
    pub state: String,
    /// Goal name → value (the converged mean).
    pub goals: BTreeMap<String, f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub error: Option<String>,
    /// The stored run (`<output>/runs/<NNN>/`) the goals were read from.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub run: Option<u32>,
}

/// The envelope row of one goal.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Extreme {
    pub goal: String,
    pub worst: Worst,
    pub worst_value: f64,
    pub worst_variant: String,
    pub best_value: f64,
    pub best_variant: String,
    /// Variants that had a value.
    pub count: usize,
}

#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct Envelope {
    pub goals: Vec<Extreme>,
    /// The variant that is worst for the most goals (ties: the earlier variant).
    pub governing: Option<String>,
}

/// Worst and best variant per goal over the finished variants. `senses` gives the bad end of
/// each goal; goals not in it count larger as worse.
pub fn envelope(outcomes: &[Outcome], senses: &BTreeMap<String, Worst>) -> Envelope {
    let mut names: Vec<&String> = vec![];
    for o in outcomes {
        for k in o.goals.keys() {
            if !names.contains(&k) {
                names.push(k);
            }
        }
    }
    let mut goals = vec![];
    for name in names {
        let w = senses.get(name).copied().unwrap_or_default();
        let vals: Vec<(&str, f64)> = outcomes.iter().filter_map(|o| o.goals.get(name).filter(|v| v.is_finite()).map(|v| (o.id.as_str(), *v))).collect();
        let Some(&first) = vals.first() else { continue };
        let (mut worst, mut best) = (first, first);
        for &v in &vals[1..] {
            if w.worse(v.1, worst.1) {
                worst = v;
            }
            if w.worse(best.1, v.1) {
                best = v;
            }
        }
        goals.push(Extreme {
            goal: name.clone(),
            worst: w,
            worst_value: worst.1,
            worst_variant: worst.0.into(),
            best_value: best.1,
            best_variant: best.0.into(),
            count: vals.len(),
        });
    }
    let mut tally: Vec<(&str, usize)> = vec![];
    for g in &goals {
        match tally.iter_mut().find(|(id, _)| *id == g.worst_variant) {
            Some(t) => t.1 += 1,
            None => tally.push((&g.worst_variant, 1)),
        }
    }
    // the earliest variant in the table wins a tie
    let order = |id: &str| outcomes.iter().position(|o| o.id == id).unwrap_or(usize::MAX);
    let governing = tally.iter().max_by(|a, b| a.1.cmp(&b.1).then(order(b.0).cmp(&order(a.0)))).map(|t| t.0.to_string());
    Envelope { goals, governing }
}

/// Everything the study page shows.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct StudyReport {
    pub title: String,
    pub lang: Lang,
    pub parameters: Vec<Parameter>,
    pub design: Design,
    pub variants: Vec<Variant>,
    pub outcomes: Vec<Outcome>,
    /// Goal → unit.
    pub units: BTreeMap<String, String>,
    pub senses: BTreeMap<String, Worst>,
    pub stamp: crate::model::Stamp,
}

/// The study as an HTML page: envelope first, then the design table with results, then a
/// chart of each goal against the parameter when only one parameter varies.
pub fn render(s: &StudyReport) -> String {
    let lang = s.lang;
    let env = envelope(&s.outcomes, &s.senses);
    let unit = |g: &str| s.units.get(g).map(|u| u.as_str()).unwrap_or("");
    let vu = |v: f64, g: &str| if unit(g).is_empty() { num(v) } else { format!("{} {}", num(v), unit(g)) };
    let mut o = html::head(&s.title, lang);
    o += &format!(
        "<h1>{}</h1><p class=\"muted small\">{} · {} {} · {}</p>",
        esc(&s.title),
        t(lang, "study"),
        html::software_attribution(&s.stamp.software),
        esc(&s.stamp.version),
        esc(&s.stamp.generated)
    );
    let done = s.outcomes.iter().filter(|o| !o.goals.is_empty()).count();
    o += &format!("<p>{} / {} {}</p>", done, s.variants.len(), if lang == Lang::Nb { "varianter har resultater" } else { "variants have results" });

    o += &format!("<h2>{}</h2>", t(lang, "envelope"));
    if let Some(g) = &env.governing {
        o += &format!("<div class=\"notice\"><b>{}: {}</b> <span class=\"muted\">({})</span></div>", t(lang, "governing"), esc(g), t(lang, "governing_note"));
    }
    o += &format!("<div class=\"wrap\"><table><tr><th>{}</th><th>{}</th><th>{}</th></tr>", t(lang, "goal"), t(lang, "worst"), t(lang, "best"));
    for e in &env.goals {
        o += &format!(
            "<tr><td>{}</td><td class=\"n\">{} {} {}</td><td class=\"n\">{} {} {}</td></tr>",
            esc(&e.goal),
            vu(e.worst_value, &e.goal),
            t(lang, "in_variant"),
            esc(&e.worst_variant),
            vu(e.best_value, &e.goal),
            t(lang, "in_variant"),
            esc(&e.best_variant)
        );
    }
    o += "</table></div>";

    let goal_names: Vec<String> = env.goals.iter().map(|e| e.goal.clone()).collect();
    o += &format!("<h2>{}</h2><div class=\"wrap\"><table><tr><th>{}</th>", t(lang, "design_table"), t(lang, "variant"));
    for p in &s.parameters {
        let u = if p.unit.is_empty() { String::new() } else { format!(" [{}]", esc(&p.unit)) };
        o += &format!("<th>{}{u}</th>", esc(p.label()));
    }
    for g in &goal_names {
        let u = if unit(g).is_empty() { String::new() } else { format!(" [{}]", esc(unit(g))) };
        o += &format!("<th>{}{u}</th>", esc(g));
    }
    o += &format!("<th>{}</th></tr>", t(lang, "status"));
    for v in &s.variants {
        let out = s.outcomes.iter().find(|o| o.id == v.id);
        let hl = if env.governing.as_deref() == Some(&v.id) { " class=\"hl\"" } else { "" };
        o += &format!("<tr{hl}><td>{}</td>", esc(&v.id));
        for x in &v.values {
            o += &format!("<td class=\"n\">{}</td>", num(*x));
        }
        for g in &goal_names {
            let worst = env.goals.iter().any(|e| &e.goal == g && e.worst_variant == v.id);
            let cell = out.and_then(|o| o.goals.get(g)).map(|x| num(*x)).unwrap_or_else(|| "–".into());
            o += &if worst { format!("<td class=\"n\"><b>{cell}</b></td>") } else { format!("<td class=\"n\">{cell}</td>") };
        }
        let st = match out {
            None => t(lang, "not_run").to_string(),
            Some(o) => match &o.error {
                Some(e) => format!("{}: {}", t(lang, "failed"), esc(e)),
                None => esc(&o.state),
            },
        };
        o += &format!("<td>{st}</td></tr>");
    }
    o += "</table></div>";

    // a chart per goal when exactly one parameter changes across the table
    let varying: Vec<usize> = (0..s.parameters.len()).filter(|&i| s.variants.iter().any(|v| v.values[i] != s.variants[0].values[i])).collect();
    if varying.len() == 1 {
        let i = varying[0];
        let p = &s.parameters[i];
        for g in &goal_names {
            let mut pts: Vec<(f64, f64)> =
                s.variants.iter().filter_map(|v| s.outcomes.iter().find(|o| o.id == v.id).and_then(|o| o.goals.get(g)).map(|y| (v.values[i], *y))).collect();
            pts.sort_by(|a, b| a.0.total_cmp(&b.0));
            if pts.len() >= 2 {
                let plot = Plot {
                    title: g.clone(),
                    x_label: if p.unit.is_empty() { p.label().into() } else { format!("{} [{}]", p.label(), p.unit) },
                    y_label: if unit(g).is_empty() { g.clone() } else { format!("{g} [{}]", unit(g)) },
                    series: vec![Series { name: g.clone(), x: pts.iter().map(|p| p.0).collect(), y: pts.iter().map(|p| p.1).collect(), unit: unit(g).to_string() }],
                    style: Default::default(),
                };
                o += &format!("<h3>{}</h3>{}", esc(g), crate::plot::svg(&plot));
            }
        }
    }
    o += html::FOOT;
    o
}

#[cfg(test)]
mod tests {
    use super::*;

    fn p(key: &str, v: Vec<f64>) -> Parameter {
        Parameter { key: key.into(), label: String::new(), unit: String::new(), values: Values::List(v) }
    }

    #[test]
    fn full_matrix() {
        let v = design(&[p("speed", vec![10.0, 20.0, 30.0]), p("cells", vec![32.0, 64.0])], Design::Full).unwrap();
        assert_eq!(v.len(), 6);
        assert_eq!(v[0].id, "V01");
        assert_eq!(v[1].values, vec![10.0, 64.0]);
        assert_eq!(v[5].values, vec![30.0, 64.0]);
        assert_eq!(v[2].settings(&[p("speed", vec![]), p("cells", vec![])])["speed"], 20.0);
    }

    #[test]
    fn one_at_a_time() {
        let v = design(&[p("a", vec![1.0, 2.0, 3.0]), p("b", vec![10.0, 20.0])], Design::OneAtATime).unwrap();
        // base (2,10), a through 1,3 (2 is base), b through 20
        let rows: Vec<_> = v.iter().map(|v| v.values.clone()).collect();
        assert_eq!(rows, vec![vec![2.0, 10.0], vec![1.0, 10.0], vec![3.0, 10.0], vec![2.0, 20.0]]);
    }

    #[test]
    fn range_and_errors() {
        assert_eq!(Values::Range { from: 1.0, to: 2.0, count: 3 }.expand().unwrap(), vec![1.0, 1.5, 2.0]);
        assert!(design(&[], Design::Full).is_err());
        assert!(design(&[p("a", vec![1.0]), p("a", vec![2.0])], Design::Full).is_err());
        let big = Parameter { key: "a".into(), label: String::new(), unit: String::new(), values: Values::Range { from: 0.0, to: 1.0, count: 100 } };
        let big2 = Parameter { key: "b".into(), ..big.clone() };
        assert!(design(&[big, big2], Design::Full).unwrap_err().contains("one-at-a-time"));
    }

    #[test]
    fn envelope_finds_worst_and_governing() {
        let o = |id: &str, a: f64, b: f64| Outcome {
            id: id.into(),
            state: "finished".into(),
            goals: [("drag".to_string(), a), ("acc".to_string(), b)].into_iter().collect(),
            error: None,
            run: None,
        };
        let outs = vec![o("V1", 1.0, -9.0), o("V2", 3.0, 2.0), o("V3", 2.0, 5.0)];
        let senses = [("acc".to_string(), Worst::AbsMax)].into_iter().collect();
        let e = envelope(&outs, &senses);
        let drag = e.goals.iter().find(|g| g.goal == "drag").unwrap();
        assert_eq!((drag.worst_variant.as_str(), drag.best_variant.as_str()), ("V2", "V1"));
        let acc = e.goals.iter().find(|g| g.goal == "acc").unwrap();
        assert_eq!((acc.worst_variant.as_str(), acc.worst_value), ("V1", -9.0));
        // V1 and V2 are worst once each: the earlier one governs
        assert_eq!(e.governing.as_deref(), Some("V1"));
    }

    #[test]
    fn study_page_renders() {
        let params = vec![p("speed", vec![10.0, 20.0])];
        let variants = design(&params, Design::Full).unwrap();
        let outcomes = vec![
            Outcome { id: "V01".into(), state: "finished".into(), goals: [("Cd".to_string(), 0.3)].into(), error: None, run: None },
            Outcome { id: "V02".into(), state: "finished".into(), goals: [("Cd".to_string(), 0.28)].into(), error: None, run: None },
        ];
        let h = render(&StudyReport { title: "Speed sweep".into(), parameters: params, variants, outcomes, ..Default::default() });
        assert!(h.contains("<svg") && h.contains("V01") && h.contains("Governing variant"));
    }
}
