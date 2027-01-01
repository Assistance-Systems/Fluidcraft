// SPDX-License-Identifier: AGPL-3.0-or-later
//! Advice on porous zones and nets: cells across the zone or the net layer, the screen model's
//! range, resistances that look like the wrong units, and very resistive zones in steady runs.
//! The catalog entries are in `rules.rs` (`bp.porous.*`).

use crate::{Facts, SolverKind};
use fluidcraft_case::porous::{ScreenModel, TWINE_RE_RANGE};
use fluidcraft_case::{Issue, NodePath};
use serde::{Deserialize, Serialize};

/// A porous zone or net of a region, as the advisor sees it.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct PorousFacts {
    /// Region and zone (tree node `regions/<region>/zones/<zone>`).
    pub region: String,
    pub zone: String,
    /// A net (screen model) rather than a porous medium.
    pub net: bool,
    /// The porous zone's size along the flow, or the net layer's thickness (None: automatic,
    /// three cells), m.
    pub across: Option<f64>,
    /// The cell size the mesh plan gives at the zone, m (None: not known before meshing).
    pub cell: Option<f64>,
    /// What the zone takes from the flow at the inlet speed, in dynamic pressures ½ ρ U²: a
    /// porous zone's pressure drop, a net's drag coefficient.
    pub loss: Option<f64>,
    /// A porous medium's resistances as typed (None: worked out from a fit): the largest
    /// viscous 1/K (1/m²) and inertial C2 (1/m).
    pub typed: Option<(f64, f64)>,
    /// The fluid's dynamic viscosity (Pa·s) and density (kg/m³).
    pub mu: f64,
    pub rho: f64,
    /// A net's solidity, screen model and twine Reynolds number at the inlet speed.
    pub solidity: Option<f64>,
    pub screen: Option<ScreenModel>,
    pub twine_re: Option<f64>,
    /// The zone as the case has it (without provenance), for fixes (`zone.set`).
    pub zone_json: serde_json::Value,
    /// The run has a free surface: its solver puts the resistance on the cells' faces, and no
    /// part of the pressure drop is lost where the resistance jumps.
    #[serde(default)]
    pub free_surface: bool,
    /// The solver of the case when it does not include porous zones and nets ("the density-based
    /// solver"); None when the zone acts.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub ignored_by: Option<String>,
}

/// Aquaculture nets towed in tests lie between these solidities ("Hydrodynamic loads on net
/// panels with different solidities", SINTEF Ocean and NTNU, J. Offshore Mech. Arct. Eng. 143(5),
/// 2021, doi:10.1115/1.4049723: 0.15 to 0.32); the screen fits are checked over about this.
pub const TESTED_SOLIDITY: (f64, f64) = (0.1, 0.35);

/// Cells a porous zone or net layer needs across it at least.
pub const MIN_CELLS_ACROSS: f64 = 3.0;

/// The steady pressure drop, in dynamic pressures, above which a zone counts as very resistive.
pub const RESISTIVE: f64 = 100.0;

/// The pressure drop per cell along the flow, in dynamic pressures, above which the jump in
/// resistance at a porous zone's faces costs a visible share of its pressure drop.
pub const CELL_LOSS: f64 = 2.0;

fn node(p: &PorousFacts) -> NodePath {
    NodePath::new(&["regions", &p.region, "zones", &p.zone])
}

fn short(x: f64) -> String {
    if x != 0.0 && (x.abs() >= 1e4 || x.abs() < 1e-2) {
        format!("{x:.2e}")
    } else {
        format!("{}", (x * 100.0).round() / 100.0)
    }
}

/// Every porous and net finding.
pub(crate) fn rules(f: &Facts, v: &mut Vec<Issue>) {
    // (the lattice always runs in time)
    let steady = f.solver != SolverKind::Lbm && f.physics.as_ref().is_some_and(|p| p.time == fluidcraft_case::setup::Time::Steady);
    for p in &f.porous {
        if let Some(solver) = &p.ignored_by {
            let what = if p.net { "net" } else { "porous zone" };
            v.push(
                Issue::warning(
                    node(p),
                    format!(
                        "{what} \"{}\" has no effect in this run: {solver} does not include {what}s yet; they act in runs of the pressure-based finite-volume solver, single-phase or free-surface",
                        p.zone
                    ),
                )
                .rule("bp.porous.solver"),
            );
            continue;
        }
        cells_across(p, v);
        if p.net {
            screen_range(p, v);
        } else {
            units(p, v);
            if !p.free_surface {
                cell_loss(p, v);
            }
        }
        if steady && !p.net {
            if let Some(k) = p.loss.filter(|k| *k > RESISTIVE) {
                v.push(
                    Issue::info(
                        node(p),
                        format!(
                            "zone \"{}\" takes about {} dynamic pressures at the inlet speed: check that its pressure drop (in the run's notes) has settled before trusting the run, and if it has not, start from a run with a lower resistance",
                            p.zone,
                            short(k)
                        ),
                    )
                    .rule("bp.porous.steady_convergence"),
                );
            }
        }
    }
}

fn cells_across(p: &PorousFacts, v: &mut Vec<Issue>) {
    let (Some(across), Some(cell)) = (p.across, p.cell) else { return };
    if cell <= 0.0 {
        return;
    }
    let n = across / cell;
    if n < MIN_CELLS_ACROSS {
        let what = if p.net { "the net layer" } else { "the zone along the flow" };
        v.push(
            Issue::warning(
                node(p),
                format!(
                    "{what} of \"{}\" is {} m thick, {:.1} cells of {} m: give it at least {MIN_CELLS_ACROSS:.0} cells across (a refinement zone around it, or a thicker layer), or the force lands on a jagged band and the velocities wiggle at its edges",
                    p.zone,
                    short(across),
                    n,
                    short(cell)
                ),
            )
            .rule("bp.porous.cells_across"),
        );
    }
}

/// A porous zone whose cells each take much of the dynamic pressure: at its faces, where the
/// resistance jumps, the collocated coupling makes the cell velocities wiggle and the pressure
/// drop comes out low by about one cell's share. The share, `1.7 λ / (λ + 1.6)` cells with λ half
/// the dynamic pressures per cell, is fitted to the pressure difference across a uniform zone
/// in a channel (validation/fv-packed-bed-ergun): 0.4 cells at λ = 0.5, 1 at λ = 2, 1.5 at λ = 8;
/// the zone's reported pressure drop (power over flow rate) misses a little less (1.2 cells at
/// λ = 8). The free-surface solver has the resistance on the faces and loses nothing
/// (fv/tests/vof_filters.rs).
fn cell_loss(p: &PorousFacts, v: &mut Vec<Issue>) {
    let (Some(loss), Some(across), Some(cell)) = (p.loss, p.across, p.cell) else { return };
    if !(across > 0.0 && cell > 0.0) {
        return;
    }
    let n = (across / cell).max(1.0);
    let per_cell = loss / n;
    if per_cell <= CELL_LOSS {
        return;
    }
    let lambda = 0.5 * per_cell;
    let error = 100.0 * 1.7 * lambda / (lambda + 1.6) / n;
    v.push(
        Issue::info(
            node(p),
            format!(
                "zone \"{}\" takes about {} dynamic pressures in each cell along the flow ({:.0} cells of {} m): where the resistance jumps at its faces the cell velocities wiggle and its pressure drop comes out low by about one cell's share, here roughly {} %; finer cells in the zone (a refinement zone around it) shrink both",
                p.zone,
                short(per_cell),
                n,
                short(cell),
                short(error)
            ),
        )
        .rule("bp.porous.cell_loss"),
    );
}

fn screen_range(p: &PorousFacts, v: &mut Vec<Issue>) {
    if let Some(sn) = p.solidity {
        if sn > TESTED_SOLIDITY.1 {
            v.push(
                Issue::info(
                    node(p),
                    format!(
                        "net \"{}\" has a solidity of {:.2}, denser than the nets the screen models were fitted to (towing tests of aquaculture netting cover 0.15 to 0.32): the models may over-predict its drag",
                        p.zone, sn
                    ),
                )
                .rule("bp.porous.screen_range"),
            );
        } else if sn < TESTED_SOLIDITY.0 {
            v.push(
                Issue::info(node(p), format!("net \"{}\" has a solidity of {:.2}, more open than the nets the screen models were fitted to (0.15 to 0.32)", p.zone, sn))
                    .rule("bp.porous.screen_range"),
            );
        }
    }
    let Some(re) = p.twine_re else { return };
    match p.screen {
        Some(ScreenModel::Loland) if re < 200.0 => {
            let mut j = p.zone_json.clone();
            j["model"]["screen"] = serde_json::json!("kristiansen_faltinsen");
            v.push(
                Issue::info(
                    node(p),
                    format!(
                        "the twines of net \"{}\" see a Reynolds number of only {:.0}: below about 200 a twine's drag rises steeply (a cylinder's drag is 1.36 at Re 100 against 1.0 at 1000), which Løland's coefficients leave out; the Reynolds-dependent screen model has it",
                        p.zone, re
                    ),
                )
                .rule("bp.porous.screen_range")
                .fix("Use the Reynolds-dependent screen model", "zone.set", serde_json::json!({"region": p.region, "zone": j})),
            );
        }
        Some(ScreenModel::KristiansenFaltinsen) if !(TWINE_RE_RANGE.0..=TWINE_RE_RANGE.1).contains(&re) => {
            v.push(
                Issue::warning(
                    node(p),
                    format!(
                        "the twines of net \"{}\" see a Reynolds number of {:.0}, outside the {:.0} to {:.0} the twine drag fit covers: it is taken at the nearest end of that range",
                        p.zone, re, TWINE_RE_RANGE.0, TWINE_RE_RANGE.1
                    ),
                )
                .rule("bp.porous.screen_range"),
            );
        }
        _ => {}
    }
}

fn units(p: &PorousFacts, v: &mut Vec<Issue>) {
    if let Some(k) = p.loss.filter(|k| *k > 1e4) {
        v.push(
            Issue::info(
                node(p),
                format!(
                    "zone \"{}\" takes about {} dynamic pressures at the inlet speed, nearly a wall: check the units (viscous 1/K in 1/m², inertial C2 in 1/m; STAR-CCM+'s P_v in kg/(m³·s) is μ/K, its P_i in kg/m⁴ is ½ ρ C2)",
                    p.zone,
                    short(k)
                ),
            )
            .rule("bp.porous.units"),
        );
        return;
    }
    if let Some((visc, _)) = p.typed {
        // a permeability above 1e-3 m² (1/K below 1000 1/m²) is coarser than gravel; a STAR-CCM+
        // viscous coefficient P_v = μ/K typed as 1/K looks like that
        if visc > 0.0 && visc < 1e3 && p.mu > 0.0 {
            v.push(
                Issue::info(
                    node(p),
                    format!(
                        "zone \"{}\" has a viscous resistance 1/K of only {} 1/m² (a permeability of {} m², coarser than gravel): if it is STAR-CCM+'s porous viscous resistance P_v (kg/(m³·s)), divide it by the viscosity μ = {:.3e} Pa·s to get 1/K = {} 1/m²",
                        p.zone,
                        short(visc),
                        short(1.0 / visc),
                        p.mu,
                        short(visc / p.mu)
                    ),
                )
                .rule("bp.porous.units"),
            );
        }
    }
}
