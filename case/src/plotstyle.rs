// SPDX-License-Identifier: AGPL-3.0-or-later
//! How a plot looks (STAR-CCM+: a plot's axis and data set properties; Fluent: the Axes and
//! Curves dialogs): its title, its horizontal axis, its first and second vertical axes, and the
//! line of each series. Everything is optional: a plot without a style draws as before, with
//! titles and ranges from its data. Studio, the plot pictures for agents and the HTML report
//! draw a plot from the same style.

use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;

/// A plot's title, axes and series.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
#[serde(default)]
pub struct PlotStyle {
    /// The title shown above the plot; the plot's name when empty.
    #[serde(skip_serializing_if = "String::is_empty")]
    pub title: String,
    /// The horizontal axis (time or step).
    #[serde(skip_serializing_if = "AxisStyle::is_default")]
    pub x: AxisStyle,
    /// The first vertical axis.
    #[serde(skip_serializing_if = "AxisStyle::is_default")]
    pub y: AxisStyle,
    /// The second vertical axis, for series in another unit. It appears when a series is on it;
    /// None keeps its automatic settings.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub y2: Option<AxisStyle>,
    /// The line of each series, by its name (a report's name).
    #[serde(skip_serializing_if = "BTreeMap::is_empty")]
    pub series: BTreeMap<String, SeriesStyle>,
}

impl PlotStyle {
    pub fn is_default(&self) -> bool {
        *self == PlotStyle::default()
    }

    /// The second axis's settings (its automatic ones when it has none of its own).
    pub fn second(&self) -> AxisStyle {
        self.y2.clone().unwrap_or_default()
    }

    /// The style of series `name` (the automatic one when it has none of its own).
    pub fn series_style(&self, name: &str) -> SeriesStyle {
        self.series.get(name).cloned().unwrap_or_default()
    }

    /// Problems with the style, in words: a locked range whose minimum is not below its
    /// maximum, a log axis locked at zero or below, a sliding window that is not positive, a
    /// colour that is not #rrggbb or a line width out of 0.5 to 10.
    pub fn problems(&self) -> Vec<String> {
        let mut v = vec![];
        for (name, a) in [("horizontal axis", Some(&self.x)), ("first axis", Some(&self.y)), ("second axis", self.y2.as_ref())] {
            let Some(a) = a else { continue };
            if let (Some(lo), Some(hi)) = (a.min, a.max) {
                if lo >= hi {
                    v.push(format!("the {name}'s locked minimum {lo} is not below its maximum {hi}"));
                }
            }
            if a.log && (a.min.is_some_and(|m| m <= 0.0) || a.max.is_some_and(|m| m <= 0.0)) {
                v.push(format!("the {name} is logarithmic, so its locked range must be above zero"));
            }
            if a.window.is_some_and(|w| !(w > 0.0 && w.is_finite())) {
                v.push(format!("the {name}'s sliding window must be above zero"));
            }
            if [a.min, a.max].iter().flatten().any(|m| !m.is_finite()) {
                v.push(format!("the {name}'s locked range must be finite"));
            }
        }
        for (n, s) in &self.series {
            if s.colour.as_deref().is_some_and(|c| parse_colour(c).is_none()) {
                v.push(format!("series \"{n}\": colour \"{}\" is not #rrggbb", s.colour.as_deref().unwrap_or_default()));
            }
            if s.width.is_some_and(|w| !(0.5..=10.0).contains(&w)) {
                v.push(format!("series \"{n}\": line width {} is not between 0.5 and 10", s.width.unwrap_or_default()));
            }
        }
        v
    }
}

/// One axis of a plot.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
#[serde(default)]
pub struct AxisStyle {
    /// The axis title; from the quantity and its unit when empty ("Physical time [s]", "Drag
    /// force [N]").
    #[serde(skip_serializing_if = "String::is_empty")]
    pub label: String,
    /// A logarithmic scale (values at or below zero are left out).
    #[serde(skip_serializing_if = "std::ops::Not::not")]
    pub log: bool,
    /// A locked lower end of the range; from the data when absent.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub min: Option<f64>,
    /// A locked upper end of the range; from the data when absent.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub max: Option<f64>,
    /// Sliding window: show only the last this much of the horizontal axis (seconds of
    /// physical time or steps, as the axis counts), so the plot follows the run.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub window: Option<f64>,
    /// A reversed axis: its values grow the other way.
    #[serde(skip_serializing_if = "std::ops::Not::not")]
    pub reverse: bool,
    /// How the tick labels write numbers.
    #[serde(skip_serializing_if = "NumberFormat::is_auto")]
    pub format: NumberFormat,
}

impl AxisStyle {
    pub fn is_default(&self) -> bool {
        *self == AxisStyle::default()
    }

    /// Whether the range is locked at either end.
    pub fn locked(&self) -> bool {
        self.min.is_some() || self.max.is_some()
    }
}

/// How an axis writes its numbers.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
#[serde(rename_all = "snake_case")]
pub enum NumberFormat {
    /// Short and plain, in powers of ten only when very large or small.
    #[default]
    Auto,
    /// This many decimals ("12.50").
    Fixed(u8),
    /// In powers of ten with this many decimals ("1.25e1").
    Scientific(u8),
}

impl NumberFormat {
    pub fn is_auto(&self) -> bool {
        *self == NumberFormat::Auto
    }

    /// `v` as this format writes it.
    pub fn format(self, v: f64) -> String {
        match self {
            NumberFormat::Auto => auto_number(v),
            NumberFormat::Fixed(n) => format!("{:.*}", n.min(12) as usize, v),
            NumberFormat::Scientific(n) => format!("{:.*e}", n.min(12) as usize, v),
        }
    }
}

/// A short label for a tick value: "0", "0.25", "1500", "2.50e-5".
pub fn auto_number(v: f64) -> String {
    let a = v.abs();
    if a == 0.0 {
        "0".into()
    } else if !(1e-3..1e5).contains(&a) {
        format!("{v:.2e}")
    } else {
        let s = format!("{v:.4}");
        s.trim_end_matches('0').trim_end_matches('.').to_string()
    }
}

/// Which vertical axis a series is drawn against.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
#[serde(rename_all = "snake_case")]
pub enum Axis {
    #[default]
    First,
    Second,
}

/// The line of one series.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
#[serde(default)]
pub struct SeriesStyle {
    /// The axis it is drawn against; when absent, the first, unless its unit differs from the
    /// first series' unit, which puts it on the second.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub axis: Option<Axis>,
    /// Its colour as "#rrggbb"; from the plot's palette, in turn, when absent.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub colour: Option<String>,
    /// Line width, pixels (0.5 to 10); 1.6 when absent.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub width: Option<f64>,
    #[serde(skip_serializing_if = "std::ops::Not::not")]
    pub dashed: bool,
    /// A dot at every sample.
    #[serde(skip_serializing_if = "std::ops::Not::not")]
    pub markers: bool,
    /// Drawn at all (a hidden series stays in the plot's data).
    #[serde(skip_serializing_if = "is_true")]
    pub visible: bool,
}

impl Default for SeriesStyle {
    fn default() -> Self {
        SeriesStyle { axis: None, colour: None, width: None, dashed: false, markers: false, visible: true }
    }
}

impl SeriesStyle {
    pub fn is_default(&self) -> bool {
        *self == SeriesStyle::default()
    }
}

fn is_true(b: &bool) -> bool {
    *b
}

/// "#rrggbb" (or "rrggbb") as red, green and blue.
pub fn parse_colour(s: &str) -> Option<[u8; 3]> {
    let h = s.trim().trim_start_matches('#');
    if h.len() != 6 || !h.is_ascii() {
        return None;
    }
    let c = |i: usize| u8::from_str_radix(&h[i..i + 2], 16).ok();
    Some([c(0)?, c(2)?, c(4)?])
}

/// Red, green and blue as "#rrggbb".
pub fn colour_hex(c: [u8; 3]) -> String {
    format!("#{:02x}{:02x}{:02x}", c[0], c[1], c[2])
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn an_empty_style_is_written_as_nothing_and_reads_back() {
        assert_eq!(serde_json::to_string(&PlotStyle::default()).unwrap(), "{}");
        let mut s = PlotStyle { title: "Forces".into(), ..Default::default() };
        s.y.log = true;
        s.x.window = Some(1000.0);
        s.y.format = NumberFormat::Fixed(2);
        s.series.insert("Drag coefficient".into(), SeriesStyle { axis: Some(Axis::Second), colour: Some("#d1420b".into()), dashed: true, ..Default::default() });
        s.series.insert("Lift".into(), SeriesStyle { visible: false, ..Default::default() });
        let j = serde_json::to_value(&s).unwrap();
        assert_eq!(j["y"], serde_json::json!({"log": true, "format": {"fixed": 2}}));
        assert_eq!(j["series"]["Drag coefficient"]["axis"], "second");
        assert_eq!(j["series"]["Lift"], serde_json::json!({"visible": false}));
        let back: PlotStyle = serde_json::from_value(j).unwrap();
        assert_eq!(back, s);
        assert!(s.problems().is_empty(), "{:?}", s.problems());
    }

    #[test]
    fn problems_are_said() {
        let mut s = PlotStyle {
            y: AxisStyle { log: true, min: Some(0.0), max: Some(-1.0), ..Default::default() },
            x: AxisStyle { window: Some(0.0), ..Default::default() },
            ..Default::default()
        };
        s.series.insert("a".into(), SeriesStyle { colour: Some("red".into()), width: Some(40.0), ..Default::default() });
        let p = s.problems().join("; ");
        for want in ["not below its maximum", "must be above zero", "sliding window", "not #rrggbb", "line width 40"] {
            assert!(p.contains(want), "{want} in {p}");
        }
    }

    #[test]
    fn colours_and_numbers() {
        assert_eq!(parse_colour("#1f6feb"), Some([0x1f, 0x6f, 0xeb]));
        assert_eq!(parse_colour("1F6FEB"), Some([0x1f, 0x6f, 0xeb]));
        assert_eq!(parse_colour("#1f6fe"), None);
        assert_eq!(colour_hex([0x1f, 0x6f, 0xeb]), "#1f6feb");
        assert_eq!(NumberFormat::Auto.format(0.25), "0.25");
        assert_eq!(NumberFormat::Auto.format(2.5e-5), "2.50e-5");
        assert_eq!(NumberFormat::Fixed(2).format(12.5), "12.50");
        assert_eq!(NumberFormat::Scientific(2).format(1250.0), "1.25e3");
    }
}
