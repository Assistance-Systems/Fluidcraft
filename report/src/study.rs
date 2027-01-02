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

/// A value an input takes: a number, or a word where the input is a choice (a fidelity, a part's
/// file) or its number has a unit of its own ("36 km/h").
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(untagged)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum Setting {
    Number(f64),
    Text(String),
}

impl Setting {
    pub fn number(&self) -> Option<f64> {
        match self {
            Setting::Number(x) => Some(*x),
            Setting::Text(_) => None,
        }
    }

    /// As it is shown: "12.5", "Draft"; of a file its name.
    pub fn words(&self) -> String {
        match self {
            Setting::Number(x) => as_given(*x),
            Setting::Text(t) => {
                // (a unit has a slash too: "5 kg/s", "20 W/(m.K)")
                let path = std::path::Path::new(t);
                let file = path.extension().is_some_and(|e| e.to_string_lossy().chars().all(char::is_alphanumeric));
                path.file_name().filter(|_| file).map_or_else(|| t.clone(), |n| n.to_string_lossy().into_owned())
            }
        }
    }
}

/// `x` without the digits that rounding leaves: 0.3, not 0.30000000000000004.
pub fn tidy(x: f64) -> f64 {
    format!("{x:.9e}").parse().unwrap_or(x)
}

/// A number as one gives it: "10", "12.5", "0.0015".
fn as_given(x: f64) -> String {
    let x = tidy(x);
    match x.abs() {
        a if a == 0.0 || (1e-4..1e7).contains(&a) => x.to_string(),
        _ => format!("{x:e}"),
    }
}

impl From<f64> for Setting {
    fn from(x: f64) -> Setting {
        Setting::Number(x)
    }
}

impl From<&str> for Setting {
    fn from(t: &str) -> Setting {
        Setting::Text(t.into())
    }
}

/// The values of a parameter: a list, or evenly spaced steps from `from` to `to`.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(untagged)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum Values {
    List(Vec<Setting>),
    /// `count` values from `from` to `to`, both included.
    Range {
        from: f64,
        to: f64,
        count: usize,
    },
}

impl Values {
    pub fn expand(&self) -> Result<Vec<Setting>, String> {
        let v = match self {
            Values::List(v) => v.clone(),
            Values::Range { from, to, count } => match count {
                0 => vec![],
                1 => vec![Setting::Number(*from)],
                n => (0..*n).map(|i| Setting::Number(tidy(from + (to - from) * i as f64 / (*n - 1) as f64))).collect(),
            },
        };
        if v.is_empty() {
            return Err("give at least one value".into());
        }
        if let Some(x) = v.iter().filter_map(Setting::number).find(|x| !x.is_finite()) {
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
    pub values: Vec<Setting>,
}

impl Variant {
    /// The variant's settings as `{key: value}`, the form the command layer's `case.set` takes.
    pub fn settings(&self, params: &[Parameter]) -> serde_json::Map<String, serde_json::Value> {
        // whole numbers as integers, so integer settings (cells) take them
        let j = |v: &Setting| match v {
            Setting::Number(v) if v.fract() == 0.0 && v.abs() < 1e15 => serde_json::json!(*v as i64),
            v => serde_json::json!(v),
        };
        params.iter().zip(&self.values).map(|(p, v)| (p.key.clone(), j(v))).collect()
    }

    /// What the variant is: "Inlet speed 12 m/s, Fidelity Draft", "Wind from the south".
    pub fn words(&self, params: &[Parameter]) -> String {
        let one = |(p, v): (&Parameter, &Setting)| {
            // a wind has a name people know
            if let Some(from) = v.number().filter(|_| p.key == "wind_from") {
                return format!("{} {}", p.label(), fluidcraft_case::wind::bearing(from));
            }
            let unit = match p.unit.as_str() {
                _ if v.number().is_none() => String::new(),
                // (a degree sign stands by its number)
                "" | "°" => p.unit.clone(),
                u => format!(" {u}"),
            };
            format!("{} {}{unit}", p.label(), v.words())
        };
        params.iter().zip(&self.values).map(one).collect::<Vec<_>>().join(", ")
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
    let vals: Vec<Vec<Setting>> = params.iter().map(|p| p.values.expand().map_err(|e| format!("{}: {e}", p.label()))).collect::<Result<_, _>>()?;
    let rows: Vec<Vec<Setting>> = match d {
        Design::Full => {
            let n = vals.iter().try_fold(1usize, |a, v| a.checked_mul(v.len())).unwrap_or(usize::MAX);
            if n > MAX_VARIANTS {
                return Err(format!("{n} variants is more than the {MAX_VARIANTS} a study may have: use fewer values, or the one-at-a-time design"));
            }
            let mut rows = vec![vec![]];
            for v in &vals {
                rows = rows.into_iter().flat_map(|r| v.iter().map(move |x| [r.clone(), vec![x.clone()]].concat())).collect();
            }
            rows
        }
        Design::OneAtATime => {
            let base: Vec<Setting> = vals.iter().map(|v| v[(v.len() - 1) / 2].clone()).collect();
            let mut rows = vec![base.clone()];
            for (i, v) in vals.iter().enumerate() {
                for x in v {
                    let mut r = base.clone();
                    r[i] = x.clone();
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
    /// The stored run (`<output>/runs/<NNN>/`) the goals were read from, by its number and folder.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub run: Option<u32>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub folder: Option<std::path::PathBuf>,
    /// The goals that were still on their way to another value when the run ended.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub still_changing: Vec<String>,
    /// How long the run took, s.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub seconds: Option<f64>,
    /// The case had a run with this set-up from before, so none was made for the study.
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub from_before: bool,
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
    /// The variant that is worst for the most of the goals that have a bad end (ties: the earlier
    /// variant). None when none has one.
    pub governing: Option<String>,
}

/// Worst and best variant per goal over the finished variants. `senses` gives the bad end of each
/// goal. A goal that is not in it has its largest value as the worst, and no say in which variant
/// governs: it may be a side force of nothing but round-off.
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
    for g in goals.iter().filter(|g| senses.contains_key(&g.goal)) {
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

/// The inputs a chart can have along its horizontal axis: those that take two or more numbers, the
/// one with the most first.
pub fn axes(params: &[Parameter], variants: &[Variant]) -> Vec<usize> {
    let taken = |i: usize| {
        let mut v: Vec<f64> = variants.iter().filter_map(|v| v.values.get(i)?.number()).collect();
        v.sort_by(f64::total_cmp);
        v.dedup();
        v.len()
    };
    let mut of: Vec<(usize, usize)> = (0..params.len()).map(|i| (i, taken(i))).filter(|x| x.1 >= 2).collect();
    of.sort_by_key(|x| std::cmp::Reverse(x.1));
    of.into_iter().map(|x| x.0).collect()
}

/// Goal `goal` against input `x` of the study: a curve for each combination of the other inputs.
/// None with fewer than two values to draw a line between.
pub fn chart(params: &[Parameter], variants: &[Variant], outcomes: &[Outcome], goal: &str, unit: &str, x: usize) -> Option<Plot> {
    let p = params.get(x)?;
    let others: Vec<usize> = (0..params.len()).filter(|&i| i != x && variants.iter().any(|v| v.values.get(i) != variants[0].values.get(i))).collect();
    let mut curves: Vec<(String, Vec<(f64, f64)>)> = vec![];
    for v in variants {
        let of = || Some((v.values.get(x)?.number()?, outcomes.iter().find(|o| o.id == v.id)?.goals.get(goal).copied().filter(|y| y.is_finite())?));
        let Some(at) = of() else { continue };
        let pick = |i: &usize| Some((params.get(*i)?.clone(), v.values.get(*i)?.clone()));
        let (ps, values): (Vec<Parameter>, Vec<Setting>) = others.iter().filter_map(pick).unzip();
        let name = if others.is_empty() { goal.to_string() } else { Variant { id: String::new(), values }.words(&ps) };
        match curves.iter_mut().find(|c| c.0 == name) {
            Some(c) => c.1.push(at),
            None => curves.push((name, vec![at])),
        }
    }
    for c in &mut curves {
        c.1.sort_by(|a, b| a.0.total_cmp(&b.0));
    }
    if curves.iter().all(|c| c.1.len() < 2) {
        return None;
    }
    let with_unit = |name: &str, unit: &str| if unit.is_empty() { name.to_string() } else { format!("{name} [{unit}]") };
    let series = curves.iter().map(|c| (c.0.clone(), fluidcraft_case::plotstyle::SeriesStyle { markers: true, ..Default::default() })).collect();
    let style = fluidcraft_case::plotstyle::PlotStyle { series, ..Default::default() };
    Some(Plot {
        title: goal.to_string(),
        x_label: with_unit(p.label(), &p.unit),
        y_label: with_unit(goal, unit),
        series: curves.into_iter().map(|(name, at)| Series { name, x: at.iter().map(|p| p.0).collect(), y: at.iter().map(|p| p.1).collect(), unit: unit.to_string() }).collect(),
        history: false,
        style,
    })
}

/// Everything the study page shows.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct StudyReport {
    pub title: String,
    /// What it is a study of, told under the title: the case, and how fine its runs are
    /// ("heatsink, Draft").
    pub of: String,
    pub lang: Lang,
    pub parameters: Vec<Parameter>,
    pub design: Design,
    pub variants: Vec<Variant>,
    pub outcomes: Vec<Outcome>,
    /// The goals the case is run for, the first of them first; the others follow by name.
    pub first: Vec<String>,
    /// Goal → unit.
    pub units: BTreeMap<String, String>,
    /// Which end of a goal is the bad one. A study that says so is of load cases: its page names
    /// the variant that governs the design. Without any it shows the lowest and the highest value.
    pub senses: BTreeMap<String, Worst>,
    /// Its variants are designs of a part, on cells too large to tell which of them is best. The page says what tells it.
    pub unsure_which_is_best: bool,
    /// What was changed in the case since the runs were made, whose values are then of the case as it was: "Speed 20 → 25
    /// m/s". Empty when nothing was.
    #[serde(default)]
    pub changed_since: String,
    pub stamp: crate::model::Stamp,
}

/// The study as an HTML page: each goal's lowest and highest value first (for load cases the worst
/// and the best), then the variants with their results, then a chart of each goal against the
/// input with the most values.
pub fn render(s: &StudyReport) -> String {
    let lang = s.lang;
    let mut env = envelope(&s.outcomes, &s.senses);
    let place = |g: &str| s.first.iter().position(|f| f == g).unwrap_or(s.first.len());
    env.goals.sort_by_key(|e| place(&e.goal));
    let unit = |g: &str| s.units.get(g).map(|u| u.as_str()).unwrap_or("");
    let vu = |v: f64, g: &str| if unit(g).is_empty() { num(v) } else { format!("{} {}", num(v), unit(g)) };
    let words = |id: &str| s.variants.iter().find(|v| v.id == id).map(|v| v.words(&s.parameters)).unwrap_or_default();
    let mut o = html::head(&s.title, lang);
    let of = if s.of.is_empty() { String::new() } else { format!(" {} {}", t(lang, "study_of"), esc(&s.of)) };
    o += &format!(
        "<h1>{}</h1><p class=\"muted small\">{}{of} · {} {} · {}</p>",
        esc(&s.title),
        t(lang, "study"),
        html::software_attribution(&s.stamp.software),
        esc(&s.stamp.version),
        esc(&s.stamp.generated)
    );
    let done = s.outcomes.iter().filter(|o| !o.goals.is_empty()).count();
    o += &format!("<p>{} / {} {}</p>", done, s.variants.len(), if lang == Lang::Nb { "varianter har resultater" } else { "variants have results" });
    if done > 0 && !s.changed_since.is_empty() {
        o += &format!("<div class=\"notice\">{} {}.</div>", t(lang, "study_changed_since"), esc(&s.changed_since));
    }

    // the goals with a bad end have their worst and best value, the others their lowest and highest
    let bad_end = |goal: &String| s.senses.contains_key(goal);
    let (judged, others): (Vec<&Extreme>, Vec<&Extreme>) = env.goals.iter().partition(|e| bad_end(&e.goal));
    for (goals, title, heads) in [(judged, "envelope", ["worst", "best"]), (others, "lowest_highest", ["lowest", "highest"])] {
        if goals.is_empty() {
            continue;
        }
        o += &format!("<h2>{}</h2>", t(lang, title));
        if let Some(g) = env.governing.as_ref().filter(|_| title == "envelope") {
            o += &format!(
                "<div class=\"notice\"><b>{}: {}</b> <span class=\"muted\">({}: {})</span></div>",
                t(lang, "governing"),
                esc(g),
                t(lang, "governing_note"),
                esc(&words(g))
            );
        }
        o += &format!("<div class=\"wrap\"><table><tr><th>{}</th><th>{}</th><th>{}</th></tr>", t(lang, "goal"), t(lang, heads[0]), t(lang, heads[1]));
        for e in goals {
            let ends = [(e.worst_value, &e.worst_variant), (e.best_value, &e.best_variant)];
            // (without a bad end the largest value is taken as the worst)
            let [a, b] = if bad_end(&e.goal) { ends } else { [ends[1], ends[0]] };
            let cell = |(v, id): (f64, &String)| {
                format!("<td class=\"n\">{} <span class=\"muted\">{} {}: {}</span></td>", vu(v, &e.goal), t(lang, "in_variant"), esc(id), esc(&words(id)))
            };
            o += &format!("<tr><td>{}</td>{}{}</tr>", esc(&e.goal), cell(a), cell(b));
        }
        o += "</table></div>";
    }
    if s.unsure_which_is_best && !env.goals.is_empty() {
        o += &format!("<p>{}</p>", t(lang, "to_pick_one"));
    }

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
            o += &format!("<td class=\"n\">{}</td>", esc(&x.words()));
        }
        for g in &goal_names {
            let worst = bad_end(g) && env.goals.iter().any(|e| &e.goal == g && e.worst_variant == v.id);
            let cell = out.and_then(|o| o.goals.get(g)).map(|x| num(*x)).unwrap_or_else(|| "–".into());
            // a value that had not settled is marked, with what that means under the table
            let cell = if out.is_some_and(|o| o.still_changing.contains(g)) { format!("{cell}*") } else { cell };
            o += &if worst { format!("<td class=\"n\"><b>{cell}</b></td>") } else { format!("<td class=\"n\">{cell}</td>") };
        }
        let st = match out {
            None => t(lang, "not_run").to_string(),
            Some(o) => match &o.error {
                Some(e) => format!("{}: {}", t(lang, "failed"), esc(e)),
                None => match o.run {
                    Some(n) => format!("{} ({} {n})", esc(&o.state), t(lang, "run_no")),
                    None => esc(&o.state),
                },
            },
        };
        o += &format!("<td>{st}</td></tr>");
    }
    o += "</table></div>";
    if s.outcomes.iter().any(|o| !o.still_changing.is_empty()) {
        o += &format!("<p class=\"muted small\">* {}</p>", t(lang, "still_changing"));
    }

    // every combination is drawn against the input with the most values; one input at a time,
    // against each of them, from the runs that have the others as the base case has them
    let axes = axes(&s.parameters, &s.variants);
    let one_by_one = s.design == Design::OneAtATime;
    for g in &goal_names {
        for &x in axes.iter().take(if one_by_one { axes.len() } else { 1 }) {
            let base = s.variants.first().map(|v| v.values.clone()).unwrap_or_default();
            let of = |v: &&Variant| !one_by_one || v.values.iter().zip(&base).enumerate().all(|(i, (a, b))| i == x || a == b);
            let variants: Vec<Variant> = s.variants.iter().filter(of).cloned().collect();
            if let Some(plot) = chart(&s.parameters, &variants, &s.outcomes, g, unit(g), x) {
                let title = if one_by_one && axes.len() > 1 { format!("{g}: {}", s.parameters[x].label()) } else { g.clone() };
                o += &format!("<h3>{}</h3>{}", esc(&title), crate::plot::svg(&plot));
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
        Parameter { key: key.into(), label: String::new(), unit: String::new(), values: Values::List(v.into_iter().map(Setting::Number).collect()) }
    }

    fn numbers(v: &[f64]) -> Vec<Setting> {
        v.iter().copied().map(Setting::Number).collect()
    }

    #[test]
    fn full_matrix() {
        let v = design(&[p("speed", vec![10.0, 20.0, 30.0]), p("cells", vec![32.0, 64.0])], Design::Full).unwrap();
        assert_eq!(v.len(), 6);
        assert_eq!(v[0].id, "V01");
        assert_eq!(v[1].values, numbers(&[10.0, 64.0]));
        assert_eq!(v[5].values, numbers(&[30.0, 64.0]));
        assert_eq!(v[2].settings(&[p("speed", vec![]), p("cells", vec![])])["speed"], 20.0);
    }

    #[test]
    fn one_at_a_time() {
        let v = design(&[p("a", vec![1.0, 2.0, 3.0]), p("b", vec![10.0, 20.0])], Design::OneAtATime).unwrap();
        // base (2,10), a through 1,3 (2 is base), b through 20
        let rows: Vec<_> = v.iter().map(|v| v.values.clone()).collect();
        assert_eq!(rows, [[2.0, 10.0], [1.0, 10.0], [3.0, 10.0], [2.0, 20.0]].map(|r| numbers(&r)));
    }

    #[test]
    fn range_and_errors() {
        assert_eq!(Values::Range { from: 1.0, to: 2.0, count: 3 }.expand().unwrap(), numbers(&[1.0, 1.5, 2.0]));
        assert_eq!(Values::Range { from: 0.1, to: 0.3, count: 3 }.expand().unwrap(), numbers(&[0.1, 0.2, 0.3]));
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
            ..Default::default()
        };
        let outs = vec![o("V1", 1.0, -9.0), o("V2", 3.0, 2.0), o("V3", 2.0, 5.0)];
        let senses = [("acc".to_string(), Worst::AbsMax)].into_iter().collect();
        let e = envelope(&outs, &senses);
        let drag = e.goals.iter().find(|g| g.goal == "drag").unwrap();
        assert_eq!((drag.worst_variant.as_str(), drag.best_variant.as_str()), ("V2", "V1"));
        let acc = e.goals.iter().find(|g| g.goal == "acc").unwrap();
        assert_eq!((acc.worst_variant.as_str(), acc.worst_value), ("V1", -9.0));
        // only the goal with a bad end has a say in which one governs
        assert_eq!(e.governing.as_deref(), Some("V1"));
        assert_eq!(envelope(&outs, &Default::default()).governing, None);
        assert_eq!(envelope(&outs, &[("drag".to_string(), Worst::Max)].into()).governing.as_deref(), Some("V2"));
        // V1 and V2 are worst once each: the earlier one governs
        let senses = [("acc".to_string(), Worst::AbsMax), ("drag".to_string(), Worst::Max)].into();
        assert_eq!(envelope(&outs, &senses).governing.as_deref(), Some("V1"));
    }

    fn found(id: &str, cd: f64) -> Outcome {
        Outcome { id: id.into(), state: "finished".into(), goals: [("Cd".to_string(), cd)].into(), ..Default::default() }
    }

    #[test]
    fn study_page_renders() {
        let params = vec![p("speed", vec![10.0, 20.0])];
        let variants = design(&params, Design::Full).unwrap();
        let outcomes = vec![Outcome { run: Some(4), still_changing: vec!["Cd".into()], ..found("V01", 0.3) }, found("V02", 0.28)];
        let study = StudyReport { title: "Speed sweep".into(), of: "wing, Draft".into(), parameters: params, variants, outcomes, ..Default::default() };
        let h = render(&study);
        assert!(h.contains("Parameter study of wing, Draft ·"), "{h}");
        assert!(h.contains("<svg") && h.contains("V01") && h.contains("Lowest") && h.contains("in V02: speed 20"), "{h}");
        // one that has not settled is marked, and the run is named
        assert!(h.contains("0.3000*") && h.contains("run 4"), "{h}");
        assert!(!h.contains("Governing variant"), "nothing says which end is the bad one");
        // designs on cells too large to tell the best of them
        assert!(!h.contains("run the study at Final"));
        let designs = StudyReport { unsure_which_is_best: true, ..study.clone() };
        assert!(render(&designs).contains("run the study at Final") && render(&StudyReport { lang: Lang::Nb, ..designs }).contains("Kjør studien på Final"));
        let mut study = StudyReport { senses: [("Cd".to_string(), Worst::Max)].into(), ..study };
        let h = render(&study);
        assert!(h.contains("Governing variant") && h.contains("Worst") && !h.contains("Lowest"), "{h}");
        // a goal without a bad end keeps its lowest and highest, and is not in bold
        study.outcomes[1].goals.insert("Cs".into(), 1e-6);
        let h = render(&study);
        assert!(h.contains("Governing variant: V01") && h.contains("Worst") && h.contains("Lowest"), "{h}");
        assert_eq!(h.matches("<td class=\"n\"><b>").count(), 1, "{h}");
    }

    /// A choice has no axis of its own: each of its values is a curve of its own, against the
    /// numbers.
    #[test]
    fn words_and_numbers_in_one_study() {
        let fidelity = Parameter { values: Values::List(vec!["Draft".into(), "Standard".into()]), ..p("Fidelity", vec![]) };
        let speed = Parameter { unit: "m/s".into(), ..p("Speed", vec![20.0, 10.0]) };
        let params = vec![fidelity, speed];
        let variants = design(&params, Design::Full).unwrap();
        assert_eq!(variants[0].words(&params), "Fidelity Draft, Speed 20 m/s");
        let wind = [Parameter { label: "Wind from".into(), unit: "°".into(), ..p("wind_from", vec![225.0, 210.0]) }];
        let from: Vec<String> = design(&wind, Design::Full).unwrap().iter().map(|v| v.words(&wind)).collect();
        assert_eq!(from, ["Wind from the south-west", "Wind from 210°"]);
        assert_eq!(axes(&params, &variants), [1]);
        let outcomes: Vec<Outcome> = [("V01", 0.3), ("V02", 0.31), ("V03", 0.28), ("V04", 0.29)].iter().map(|x| found(x.0, x.1)).collect();
        let c = chart(&params, &variants, &outcomes, "Cd", "", 1).unwrap();
        assert_eq!(c.x_label, "Speed [m/s]");
        let curves: Vec<(&str, &[f64], &[f64])> = c.series.iter().map(|s| (s.name.as_str(), &s.x[..], &s.y[..])).collect();
        assert_eq!(curves, [("Fidelity Draft", &[10.0, 20.0][..], &[0.31, 0.3][..]), ("Fidelity Standard", &[10.0, 20.0][..], &[0.29, 0.28][..])]);
        // every value is in view, that of the first speed too
        let y = crate::plot::ranges(&c).first.unwrap();
        assert!(y.0 < 0.28 && y.1 > 0.31, "{y:?}");
        // a file is called by its name, and a number is as it was given
        assert_eq!(["/parts/wing b.stl", "5.5 kg/s", "20 W/(m.K)"].map(|t| Setting::from(t).words()), ["wing b.stl", "5.5 kg/s", "20 W/(m.K)"]);
        assert_eq!([10.0, 12.5, -0.0015, 0.1 + 0.2, 0.0, 1.5e-5, 2.5e8].map(|x| Setting::from(x).words()), ["10", "12.5", "-0.0015", "0.3", "0", "1.5e-5", "2.5e8"]);
        assert!(axes(&params[..1], &design(&params[..1], Design::Full).unwrap()).is_empty());
    }
}
