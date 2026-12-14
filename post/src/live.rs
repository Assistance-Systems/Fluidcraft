// SPDX-License-Identifier: AGPL-3.0-or-later
//! Live values in a scene's text: the time, step, run, case and report values of the sample
//! nearest the fields a drawing shows. An annotation's text holds placeholders (`{time}`,
//! `{step}`, `{run}`, `{case}`, `{report:Drag force}`, `{report:Drag force:.3}`) that [`expand`]
//! fills in when the drawing is painted, so the GPU view, Save picture and the CPU raster
//! (`scene.render`) write the same words.

/// What a drawing knows about the moment it shows. One place for the time and step of a drawing,
/// so that something that plays back a run can set them.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Live {
    /// Physical time, s; None before a run (the mesh).
    pub time: Option<f64>,
    pub step: Option<u64>,
    /// A steady run: its time is its iteration, so `{time}` says that.
    pub steady: bool,
    /// "run 3" or "this run"; empty when unknown.
    pub run: String,
    /// The case's name.
    pub case: String,
    /// Each report's value at the sample nearest the fields shown, in the report's display unit:
    /// (name, value, unit). NaN = no value.
    pub reports: Vec<(String, f64, String)>,
}

/// A time for people: "0.250 s", "12.00 ms".
pub fn time_text(t: f64) -> String {
    if t == 0.0 || t.abs() >= 0.1 {
        format!("{t:.3} s")
    } else {
        format!("{:.2} ms", t * 1e3)
    }
}

/// A report value for a label: four significant figures, or `decimals` decimals when given.
fn value_text(v: f64, decimals: Option<usize>) -> String {
    if !v.is_finite() {
        return "-".into();
    }
    match decimals {
        Some(n) => format!("{v:.n$}"),
        None => crate::colormap::label(v),
    }
}

/// `text` with its placeholders filled in from `live` (None: nothing is known, so each shows "-").
/// A placeholder that is not one of the above, or names a report the case does not have, is left
/// as it is, so a mistake shows.
pub fn expand(text: &str, live: Option<&Live>) -> String {
    // "Show time and step" of a steady run: the iteration, once
    if let Some(l) = live.filter(|l| l.steady && text == fluidcraft_case::scene::TIME_AND_STEP) {
        return format!("Iteration {}", l.step.map_or_else(|| "-".to_string(), |s| s.to_string()));
    }
    if !text.contains('{') {
        return text.to_string();
    }
    let mut out = String::with_capacity(text.len() + 16);
    let mut rest = text;
    while let Some(open) = rest.find('{') {
        out.push_str(&rest[..open]);
        let after = &rest[open + 1..];
        let Some(close) = after.find('}') else {
            out.push_str(&rest[open..]);
            return out;
        };
        let key = &after[..close];
        match fill(key, live) {
            Some(v) => out.push_str(&v),
            None => {
                out.push('{');
                out.push_str(key);
                out.push('}');
            }
        }
        rest = &after[close + 1..];
    }
    out.push_str(rest);
    out
}

fn fill(key: &str, live: Option<&Live>) -> Option<String> {
    let dash = || "-".to_string();
    match key.trim() {
        "time" => Some(match live {
            Some(l) if l.steady => l.step.map_or_else(dash, |s| format!("iteration {s}")),
            _ => live.and_then(|l| l.time).map_or_else(dash, time_text),
        }),
        "step" => Some(live.and_then(|l| l.step).map_or_else(dash, |s| s.to_string())),
        "run" => Some(live.map(|l| l.run.clone()).filter(|r| !r.is_empty()).unwrap_or_else(dash)),
        "case" => Some(live.map(|l| l.case.clone()).filter(|r| !r.is_empty()).unwrap_or_else(dash)),
        k => {
            let spec = k.strip_prefix("report:")?;
            // "Name" or "Name:.3": the number of decimals follows the last colon
            let (name, decimals) = match spec.rsplit_once(':') {
                Some((n, d)) if d.trim().strip_prefix('.').is_some_and(|x| !x.is_empty() && x.chars().all(|c| c.is_ascii_digit())) => {
                    (n.trim(), d.trim()[1..].parse::<usize>().ok().map(|n| n.min(12)))
                }
                _ => (spec.trim(), None),
            };
            let Some(l) = live else { return Some(dash()) };
            let (_, v, unit) = l.reports.iter().find(|(n, _, _)| n == name)?;
            let num = value_text(*v, decimals);
            Some(if unit.trim().is_empty() || !v.is_finite() { num } else { format!("{num} {unit}") })
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn live() -> Live {
        Live {
            time: Some(0.25),
            step: Some(120),
            steady: false,
            run: "run 3".into(),
            case: "Hull".into(),
            reports: vec![("Drag force".into(), 12.34567, "N".into()), ("Cd".into(), 0.31, "".into())],
        }
    }

    #[test]
    fn placeholders_are_filled_from_the_sample() {
        let l = live();
        assert_eq!(expand("t = {time}, step {step}", Some(&l)), "t = 0.250 s, step 120");
        assert_eq!(expand("{case} / {run}", Some(&l)), "Hull / run 3");
        assert_eq!(expand("{report:Drag force}", Some(&l)), "12.3457 N");
        assert_eq!(expand("{report:Drag force:.3}", Some(&l)), "12.346 N");
        assert_eq!(expand("Cd {report:Cd:.1}", Some(&l)), "Cd 0.3");
        // a time below 0.1 s is in ms
        assert_eq!(expand("{time}", Some(&Live { time: Some(0.012), ..Live::default() })), "12.00 ms");
    }

    #[test]
    fn a_steady_run_says_its_iteration_not_a_time() {
        let l = Live { steady: true, time: Some(2000.0), step: Some(2000), ..Live::default() };
        assert_eq!(expand(fluidcraft_case::scene::TIME_AND_STEP, Some(&l)), "Iteration 2000");
        assert_eq!(expand("at {time}", Some(&l)), "at iteration 2000");
    }

    #[test]
    fn what_is_not_known_shows_so() {
        assert_eq!(expand("step {step}, {time}", None), "step -, -");
        assert_eq!(expand("{report:Drag force}", None), "-");
        // a mistake stays visible; a plain brace is left alone
        assert_eq!(expand("{report:Nope} {colour} {", Some(&live())), "{report:Nope} {colour} {");
        assert_eq!(expand("no placeholders", None), "no placeholders");
        assert_eq!(expand("{report:Drag force}", Some(&Live { reports: vec![("Drag force".into(), f64::NAN, "N".into())], ..Live::default() })), "-");
    }
}
