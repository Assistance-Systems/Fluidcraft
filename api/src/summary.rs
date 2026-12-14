//! `report.summary`: the settings of a case as plain Markdown or JSON, for diffs in git and e-mail
//! (STAR-CCM+: Summary Report; Fluent: Settings summary). Read-only; nothing but settings in it.

use fluidcraft::case::Case;
use fluidcraft_case::resolved::Source;
use serde_json::{json, Value};

/// Where a shown value came from, in words.
fn source_word(s: &Source) -> String {
    match s {
        Source::User => "set by you".into(),
        Source::Auto { rule, formula, .. } if rule == "default" => formula.clone(),
        Source::Auto { formula, .. } => format!("automatic: {formula}"),
    }
}

/// The summary as a JSON value: `title`, `settings` (group, name, value, unit, source),
/// `objects` (the setup's objects by folder) and `values` (automatic values with their source).
pub fn build(case: &Case, name: &str, part_size: Option<[f64; 3]>, values: Vec<Value>) -> Value {
    let settings: Vec<Value> = crate::report::settings(case, part_size, false)
        .iter()
        .map(|s| json!({"group": s.group, "name": s.name, "value": s.value.value, "unit": s.unit, "source": source_word(&s.value.source)}))
        .collect();
    let j = serde_json::to_value(&case.setup).unwrap_or_default();
    let mut objects = serde_json::Map::new();
    for key in ["materials", "parts", "physics", "regions", "bodies", "panels", "frames", "acoustics"] {
        let names: Vec<Value> = j[key].as_array().map(|a| a.iter().filter_map(|o| o["name"].as_str()).map(|n| json!(n)).collect()).unwrap_or_default();
        if !names.is_empty() {
            objects.insert(key.into(), Value::Array(names));
        }
    }
    let values: Vec<Value> = values
        .into_iter()
        .map(|v| {
            let how = if v["auto"] == true && v["locked"] != true { "automatic".to_string() } else { "set by you".into() };
            json!({"node": v["node"], "field": v["field"], "value": v["value"], "source": how})
        })
        .collect();
    json!({"title": format!("Settings summary: {name}"), "settings": settings, "objects": objects, "values": values})
}

fn cell(v: &Value) -> String {
    let t = match v {
        Value::String(s) => s.clone(),
        Value::Null => String::new(),
        o => o.to_string(),
    };
    t.replace('|', "\\|").replace('\n', " ")
}

/// The same summary as Markdown: one table per section, sorted as in the case.
pub fn markdown(s: &Value) -> String {
    let mut out = format!("# {}\n\n", s["title"].as_str().unwrap_or("Settings summary"));
    let mut groups: Vec<(String, Vec<&Value>)> = vec![];
    for r in s["settings"].as_array().into_iter().flatten() {
        let g = r["group"].as_str().unwrap_or("").to_string();
        match groups.iter_mut().find(|(n, _)| *n == g) {
            Some((_, v)) => v.push(r),
            None => groups.push((g, vec![r])),
        }
    }
    for (g, rows) in groups {
        out += &format!("## {g}\n\n| Setting | Value | Source |\n|---|---|---|\n");
        for r in rows {
            let unit = r["unit"].as_str().filter(|u| !u.is_empty()).map(|u| format!(" {u}")).unwrap_or_default();
            out += &format!("| {} | {}{} | {} |\n", cell(&r["name"]), cell(&r["value"]), unit, cell(&r["source"]));
        }
        out.push('\n');
    }
    if let Some(o) = s["objects"].as_object().filter(|o| !o.is_empty()) {
        out += "## Objects\n\n";
        for (k, names) in o {
            let list: Vec<String> = names.as_array().into_iter().flatten().map(cell).collect();
            out += &format!("- {k}: {}\n", list.join(", "));
        }
        out.push('\n');
    }
    if let Some(v) = s["values"].as_array().filter(|v| !v.is_empty()) {
        out += "## Automatic values\n\n| Node | Field | Value | Source |\n|---|---|---|---|\n";
        for r in v {
            out += &format!("| {} | {} | {} | {} |\n", cell(&r["node"]), cell(&r["field"]), cell(&r["value"]), cell(&r["source"]));
        }
        out.push('\n');
    }
    out
}
