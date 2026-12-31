// SPDX-License-Identifier: AGPL-3.0-or-later
//! Advice on evaporation and condensation at a free surface (the Lee model, `bp.lee.*`): a
//! coefficient set by hand that is too small for the mesh, walls hot enough to boil the liquid
//! on them (nucleate boiling, which is not modelled), and a time step set by hand longer than a
//! vapour (or condensate) film one cell thick takes to grow by a cell. The catalog entries are
//! in `rules.rs`.
//!
//! The estimates:
//!
//! * The Lee term pulls a surface cell back to saturation at r ρ L/(T_sat ρc) per second per
//!   kelvin, heat crosses the cell at k/(ρc Δx²); their ratio r ρ L Δx²/(k T_sat) should be
//!   about 10 or more, the margin of the automatic coefficients
//!   ([`fluidcraft_case::evaporation::mesh_coefficient`]); below 1 the surface sits well off
//!   saturation and heat passes it, and the answer changes with the mesh, the sensitivity the
//!   reviews report (Kharangate & Mudawar 2017, §4.2.3).
//! * A film of vapour (on a hot wall) or of condensate (on a cold one) one cell thick conducts
//!   q = k ΔT/Δx and grows by q/(ρ L) per second, so it takes ρ L Δx²/(k ΔT) to grow by a cell
//!   (the Stefan problem: Alexiades & Solomon 1993, ch. 2).
//! * Water at 1 atm boils in bubbles on a wall from about 5 K above saturation (about 10⁴ W/m²)
//!   up to the critical heat flux near 30 K, in transition boiling up to the Leidenfrost point
//!   near 120 K, and under a vapour film beyond it (the boiling curve: Nukiyama 1934; Incropera,
//!   DeWitt, Bergman & Lavine 2007, §10.3).

use crate::{Facts, SolverKind};
use fluidcraft_case::evaporation::{mesh_coefficient, Evaporation, COEFFICIENT_MARGIN};
use fluidcraft_case::units::written;
use fluidcraft_case::{Issue, NodePath};
use serde::{Deserialize, Serialize};
use serde_json::json;

/// Evaporation and condensation of a free-surface physics, and what judging them takes.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct EvaporationFacts {
    /// Physics name (tree node `physics/<name>/evaporation`).
    pub physics: String,
    /// The settings, automatic values brought up to date.
    pub evaporation: Evaporation,
    /// The liquid's and the vapour's densities (kg/m³) and conductivities (W/(m K)); a
    /// conductivity of 0 is not known.
    pub rho_liquid: f64,
    pub rho_vapour: f64,
    pub k_liquid: f64,
    pub k_vapour: f64,
    /// The cells at the free surface, m (None: not known before meshing).
    pub cell: Option<f64>,
    /// A time step set by the user, s (None: automatic).
    pub dt: Option<f64>,
    /// Walls held at a temperature or given a heat flux.
    pub walls: Vec<HeatedWall>,
}

/// A wall of a free-surface region held at a temperature or given a heat flux.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct HeatedWall {
    /// Region and boundary (tree node `regions/<region>/<boundary>`).
    pub region: String,
    pub boundary: String,
    /// Its temperature, K, or the heat flux into the fluid, W/m².
    pub temperature: Option<f64>,
    pub heat_flux: Option<f64>,
}

/// Wall superheat at which water at 1 atm starts to boil in bubbles on the wall, K (the onset
/// of nucleate boiling; Incropera et al. 2007, §10.3, Fig. 10.4).
pub const NUCLEATE_ONSET: f64 = 5.0;

/// Wall superheat of the Leidenfrost point of water at 1 atm, about 120 K: beyond it a vapour
/// film covers the wall (film boiling; Incropera et al. 2007, §10.3, Fig. 10.4).
pub const LEIDENFROST: f64 = 120.0;

/// Heat flux at the onset of nucleate boiling of water at 1 atm, W/m² (Incropera et al. 2007,
/// Fig. 10.4: about 10⁴ W/m² at 5 K).
pub const ONSET_FLUX: f64 = 1e4;

fn sci(x: f64) -> String {
    if x != 0.0 && (x.abs() >= 1e4 || x.abs() < 1e-2) {
        format!("{x:.2e}")
    } else {
        format!("{}", (x * 1000.0).round() / 1000.0)
    }
}

/// The largest "nice" number (1, 2 or 5 times a power of ten) at or below `x`.
fn nice_below(x: f64) -> f64 {
    let p = 10f64.powf(x.log10().floor());
    [5.0, 2.0, 1.0].into_iter().map(|m| m * p).find(|v| *v <= x * (1.0 + 1e-12)).unwrap_or(p)
}

pub(crate) fn rules(f: &Facts, v: &mut Vec<Issue>) {
    if f.solver != SolverKind::Fv {
        return;
    }
    let Some(e) = &f.evaporation else { return };
    let (ts, lh) = (e.evaporation.saturation_temperature.value, e.evaporation.latent_heat.value);
    if !(ts > 0.0 && lh > 0.0) {
        // not known yet: the set-up check asks for them
        return;
    }
    coefficient(e, ts, lh, v);
    walls(e, ts, v);
    time_step(e, ts, lh, v);
}

/// A coefficient set by hand that leaves the surface cell slower than conduction across it.
fn coefficient(e: &EvaporationFacts, ts: f64, lh: f64, v: &mut Vec<Issue>) {
    let Some(cell) = e.cell.filter(|c| *c > 0.0) else { return };
    let k = e.k_liquid.max(e.k_vapour);
    if !(k > 0.0) {
        return;
    }
    let ev = &e.evaporation;
    for (evaporating, r, rho) in [(true, &ev.evaporation_coefficient, e.rho_liquid), (false, &ev.condensation_coefficient, e.rho_vapour)] {
        if r.is_auto() || !(rho > 0.0) {
            continue;
        }
        let ratio = r.value * rho * lh * cell * cell / (k * ts);
        if ratio >= COEFFICIENT_MARGIN {
            continue;
        }
        let auto = mesh_coefficient(k, ts, rho, lh, cell);
        let (which, into, beyond) = if evaporating { ("evaporation", "vapour", "liquid") } else { ("condensation", "liquid", "vapour") };
        let mut fixed = ev.clone();
        if evaporating {
            fixed.evaporation_coefficient = Evaporation::default_coefficient();
        } else {
            fixed.condensation_coefficient = Evaporation::default_coefficient();
        }
        let text = format!(
            "the {which} coefficient of {} 1/s turns a surface cell of {} into {into} only {} times as fast as heat crosses the cell (about {COEFFICIENT_MARGIN} or more keeps the surface at saturation): the surface drifts {} saturation, heat passes it into the {beyond} beyond, and the result changes with the mesh",
            sci(r.value),
            written(cell, "m", sci),
            sci(ratio),
            if evaporating { "above" } else { "below" },
        );
        let issue = if ratio < 1.0 {
            Issue::warning(NodePath::new(&["physics", &e.physics, "evaporation"]), text)
        } else {
            Issue::info(NodePath::new(&["physics", &e.physics, "evaporation"]), text)
        };
        v.push(issue.rule("bp.lee.coefficient").fix(
            format!("Let FluidCraft choose it ({} 1/s for these cells)", sci(auto)),
            "evaporation.set",
            json!({"physics": e.physics, "evaporation": fixed}),
        ));
    }
}

/// Walls hot enough to boil the liquid on them in bubbles, which the run does not model.
fn walls(e: &EvaporationFacts, ts: f64, v: &mut Vec<Issue>) {
    for w in &e.walls {
        let node = NodePath::new(&["regions", &w.region, &w.boundary]);
        let how = match (w.temperature, w.heat_flux) {
            (Some(t), _) if t - ts > NUCLEATE_ONSET && t - ts < LEIDENFROST => {
                format!("is {} K above the saturation temperature ({})", sci(t - ts), written(ts, "K", sci))
            }
            (None, Some(q)) if q > ONSET_FLUX => format!("gives the fluid {} W/m²", sci(q)),
            _ => continue,
        };
        v.push(
            Issue::warning(
                node,
                format!(
                    "wall \"{}\" {how}: liquid on it would boil in bubbles that grow on the wall and leave it (nucleate boiling, for water at 1 atm from about {NUCLEATE_ONSET} K or {} W/m² up to the critical heat flux near 30 K; transition boiling up to about {LEIDENFROST} K). Wall boiling is not modelled: the run conducts the wall's heat into the liquid and evaporates it where it is superheated, so where liquid touches the wall its heat transfer can be far too low",
                    w.boundary,
                    sci(ONSET_FLUX)
                ),
            )
            .rule("bp.lee.wall_boiling")
            .hint("trust the run where a vapour film covers the wall (film boiling, beyond the Leidenfrost point) or where the wall's heat reaches the surface by conduction; for nucleate boiling use a correlation (Rohsenow 1952) for the wall's heat transfer"),
        );
    }
}

/// A time step set by hand longer than a film one cell thick takes to grow by a cell.
fn time_step(e: &EvaporationFacts, ts: f64, lh: f64, v: &mut Vec<Issue>) {
    let (Some(dt), Some(cell)) = (e.dt.filter(|d| *d > 0.0), e.cell.filter(|c| *c > 0.0)) else { return };
    // the quickest film: (time to grow by a cell, wall, superheat, film)
    let mut quickest: Option<(f64, &HeatedWall, f64, &str)> = None;
    for w in &e.walls {
        let Some(t) = w.temperature else { continue };
        let d = t - ts;
        let (rho, k, film) = if d > 0.0 { (e.rho_vapour, e.k_vapour, "vapour") } else { (e.rho_liquid, e.k_liquid, "condensate") };
        if d.abs() < 1e-9 || !(k > 0.0 && rho > 0.0) {
            continue;
        }
        let tau = rho * lh * cell * cell / (k * d.abs());
        if quickest.is_none_or(|q| tau < q.0) {
            quickest = Some((tau, w, d, film));
        }
    }
    let Some((tau, w, d, film)) = quickest else { return };
    if dt <= tau {
        return;
    }
    let want = nice_below(tau);
    v.push(
        Issue::warning(
            NodePath::new(&["physics", &e.physics]),
            format!(
                "a {film} film one cell ({}) thick on wall \"{}\", {} K from saturation, grows by a cell in about {} s, and the time step is {} s: the film's growth at the start, and the surface's speed with it, are not followed step by step",
                written(cell, "m", sci),
                w.boundary,
                sci(d),
                sci(tau),
                sci(dt)
            ),
        )
        .rule("bp.lee.time_step")
        .fix(format!("Set the time step to {} s", sci(want)), "value.set", json!({"node": format!("physics/{}", e.physics), "field": "time_step", "value": want})),
    );
}
