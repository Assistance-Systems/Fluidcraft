// SPDX-License-Identifier: AGPL-3.0-or-later
//! The hull pressure panel and numerical health (VOF mass error, interface CFL) parts of a
//! report. The values come from `fluidcraft-motion` (REP-04/10) and the solver; this module only
//! turns them into report sections.

use crate::model::Light;
use fluidcraft_motion::panels::PanelSummary;
use serde::Serialize;

/// One hull panel's row.
#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct PanelRow {
    pub name: String,
    /// Peak area-averaged pressure [Pa].
    pub peak: f64,
    pub t_peak: f64,
    pub rise_time: Option<f64>,
    pub area_at_peak: f64,
}

/// Hull panel pressures, worst first.
#[derive(Clone, Debug, Default, PartialEq, Serialize)]
pub struct PanelSection {
    pub rows: Vec<PanelRow>,
    /// What the values come from and how to read them, in the report's language: shown under
    /// the table.
    pub notes: Vec<String>,
}

impl PanelSection {
    pub fn new(summary: &[PanelSummary]) -> PanelSection {
        let mut rows: Vec<PanelRow> =
            summary.iter().map(|p| PanelRow { name: p.name.clone(), peak: p.peak, t_peak: p.t_peak, rise_time: p.rise_time, area_at_peak: p.area_at_peak }).collect();
        rows.sort_by(|a, b| b.peak.total_cmp(&a.peak).then_with(|| a.name.cmp(&b.name)));
        // panels that never got wet go last
        rows.sort_by_key(|r| !r.peak.is_finite());
        PanelSection { rows, notes: vec![] }
    }
}

/// A numerical-health check: a measured value against a limit, with the rule.
#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct Health {
    pub name: String,
    pub value: String,
    pub limit: String,
    pub light: Light,
    /// What the check is and why, in plain words.
    pub rule: String,
}

impl Health {
    /// Relative VOF mass (volume) error of the water: green below `ok`, yellow below `5·ok`.
    pub fn vof_mass_error(rel: f64, ok: f64, nb: bool) -> Health {
        let light = grade(rel.abs(), ok, 5.0 * ok);
        Health {
            name: if nb { "VOF-massefeil (vann)".into() } else { "VOF mass error (water)".into() },
            value: format!("{} %", crate::html::num(rel * 100.0)),
            limit: format!("< {} %", crate::html::num(ok * 100.0)),
            light,
            rule: if nb {
                "Endring i vannvolum over kjøringen delt på startvolumet. En stor feil betyr at grenseflaten lekker, og trykk og oppdrift blir feil.".into()
            } else {
                "Change of water volume over the run divided by the initial volume. A large error means the interface leaks, so pressures and buoyancy are off.".into()
            },
        }
    }

    /// Time steps where the interface Courant number went above its limit.
    pub fn interface_cfl(violations: usize, steps: usize, limit: f64, nb: bool) -> Health {
        let frac = if steps == 0 { 0.0 } else { violations as f64 / steps as f64 };
        let light = if violations == 0 { Light::Green } else { grade(frac, 0.0, 0.02) };
        Health {
            name: if nb { "Grenseflate-CFL".into() } else { "Interface CFL".into() },
            value: if nb { format!("{violations} av {steps} tidssteg over grensen") } else { format!("{violations} of {steps} time steps above the limit") },
            limit: format!("CFL ≤ {}", crate::html::num(limit)),
            light,
            rule: if nb {
                "Over grensen blir VOF-skjemaet mer diffusivt og grenseflaten smøres ut, nettopp under anslaget.".into()
            } else {
                "Above the limit the VOF scheme turns more diffusive and smears the interface, right during the impact.".into()
            },
        }
    }
}

fn grade(x: f64, green: f64, yellow: f64) -> Light {
    if !x.is_finite() {
        Light::Red
    } else if x <= green {
        Light::Green
    } else if x <= yellow {
        Light::Yellow
    } else {
        Light::Red
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn panels_worst_first_dry_last() {
        let p = |n: &str, v: f64| PanelSummary { name: n.into(), peak: v, t_peak: 0.1, rise_time: None, area_at_peak: 0.0 };
        let s = PanelSection::new(&[p("A", 1e4), p("B", f64::NAN), p("C", 5e4)]);
        let names: Vec<&str> = s.rows.iter().map(|r| r.name.as_str()).collect();
        assert_eq!(names, ["C", "A", "B"]);
    }

    #[test]
    fn health_lights() {
        assert_eq!(Health::vof_mass_error(1e-4, 1e-3, false).light, Light::Green);
        assert_eq!(Health::vof_mass_error(3e-3, 1e-3, false).light, Light::Yellow);
        assert_eq!(Health::interface_cfl(0, 100, 0.25, false).light, Light::Green);
        assert_eq!(Health::interface_cfl(50, 100, 0.25, true).light, Light::Red);
    }
}
