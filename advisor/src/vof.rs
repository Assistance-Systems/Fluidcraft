// SPDX-License-Identifier: AGPL-3.0-or-later
//! Advice for free-surface (VOF) runs: physics zones that reach through the still water level
//! (`bp.free_surface.zone_crossing`), and surface tension (`bp.surface_tension.*`): whether the
//! flow needs it (Weber and Bond numbers, with the capillary number for the record), whether it
//! does any good, the cells across the radius of what it shapes, and the capillary time step.
//! The catalog entries are in `rules.rs`.

use crate::{Facts, SolverKind};
use fluidcraft_case::units::written;
use fluidcraft_case::{Issue, NodePath};
use serde::{Deserialize, Serialize};
use serde_json::json;

/// What kind of physics zone a [`SurfaceZoneFacts`] is.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum SurfaceZoneKind {
    Porous,
    Net,
    Vegetation,
    Disk,
    Fan,
}

/// A physics zone of a free-surface region against the still water level of the start.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct SurfaceZoneFacts {
    /// Region and zone (tree node `regions/<region>/zones/<zone>`).
    pub region: String,
    pub zone: String,
    pub kind: SurfaceZoneKind,
    /// The zone's lowest and highest points along the upward direction (against gravity, z
    /// without it), m.
    pub bottom: f64,
    pub top: f64,
    /// The still water level along the same direction, m.
    pub level: f64,
}

/// Surface tension of a free surface, as set, or as it would be when it is off.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct SurfaceTensionFacts {
    /// Physics name (tree node `physics/<name>/surface_tension`).
    pub physics: String,
    /// Surface tension is on.
    pub on: bool,
    /// σ, N/m: the physics' own when on, else the known value of its liquid against its gas (0:
    /// not known).
    pub sigma: f64,
    /// The liquid's and the gas's densities (kg/m³) and the liquid's dynamic viscosity (Pa·s).
    pub rho_liquid: f64,
    pub rho_gas: f64,
    pub mu_liquid: f64,
    /// Gravity's magnitude, m/s² (None: off).
    pub g: Option<f64>,
    /// The flow's speed, m/s: the fastest inlet's (0 when no inlet drives it).
    pub speed: f64,
    /// The part's smallest size, m (None: no part).
    pub length: Option<f64>,
    /// The cells at the free surface, m (None: not known before meshing).
    pub cell: Option<f64>,
    /// A time step set by the user, s (None: automatic).
    pub dt: Option<f64>,
}

impl SurfaceTensionFacts {
    /// The capillary length √(σ/(Δρ g)), m; None without gravity or σ.
    pub fn capillary_length(&self) -> Option<f64> {
        let g = self.g.filter(|g| *g > 0.0)?;
        let drho = self.rho_liquid - self.rho_gas;
        (self.sigma > 0.0 && drho > 0.0).then(|| fluidcraft_case::surface_tension::capillary_length(self.sigma, drho, g))
    }

    /// The Weber number ρ_l U² L/σ at the part's size (None: no part, no speed or no σ).
    pub fn weber(&self) -> Option<f64> {
        let l = self.length?;
        (self.sigma > 0.0 && self.speed > 0.0).then(|| fluidcraft_case::surface_tension::weber(self.rho_liquid, self.speed, l, self.sigma))
    }

    /// The Bond number Δρ g L²/σ at the part's size (None: no part, no gravity or no σ).
    pub fn bond(&self) -> Option<f64> {
        let (l, g) = (self.length?, self.g.filter(|g| *g > 0.0)?);
        (self.sigma > 0.0).then(|| fluidcraft_case::surface_tension::bond(self.rho_liquid - self.rho_gas, g, l, self.sigma))
    }

    /// The capillary number μ_l U/σ (None: no speed or no σ).
    pub fn capillary(&self) -> Option<f64> {
        (self.sigma > 0.0 && self.speed > 0.0).then(|| fluidcraft_case::surface_tension::capillary_number(self.mu_liquid, self.speed, self.sigma))
    }
}

/// Weber and Bond numbers below which surface tension is as strong as what drives the flow.
pub const MATTERS_BELOW: f64 = 10.0;

/// Weber and Bond numbers above which surface tension hardly changes the flow.
pub const NEGLIGIBLE_ABOVE: f64 = 1000.0;

/// Cells across the radius of a drop, a bubble or a meniscus, at the least.
pub const CELLS_PER_RADIUS: f64 = 10.0;

fn short(x: f64) -> String {
    if x != 0.0 && (x.abs() >= 1e4 || x.abs() < 1e-2) {
        format!("{x:.2e}")
    } else {
        format!("{}", (x * 100.0).round() / 100.0)
    }
}

/// Every free-surface finding.
pub(crate) fn rules(f: &Facts, v: &mut Vec<Issue>) {
    if f.solver != SolverKind::Fv {
        return;
    }
    zones(f, v);
    if let Some(st) = &f.surface_tension {
        surface_tension(st, v);
    }
}

/// Zones through the still water level: a disk or fan pushes on one fluid only; a porous zone
/// or net holds each fluid back by its own law.
fn zones(f: &Facts, v: &mut Vec<Issue>) {
    for z in &f.surface_zones {
        if !(z.bottom < z.level && z.level < z.top) {
            continue;
        }
        let node = NodePath::new(&["regions", &z.region, "zones", &z.zone]);
        let under = (z.level - z.bottom) / (z.top - z.bottom);
        let span = format!("reaches from {} to {}, through the still water level at {}", written(z.bottom, "m", short), written(z.top, "m", short), written(z.level, "m", short));
        let issue = match z.kind {
            SurfaceZoneKind::Disk => Issue::warning(
                node,
                format!(
                    "propeller disk \"{}\" {span}: it pushes only on the water in its cells, {:.0} % of its height at the start, and gives that much less thrust; a real propeller this close to the surface also draws air down to its blades (ventilation) and loses more, which the disk does not model",
                    z.zone,
                    100.0 * under
                ),
            )
            .hint("if it should push with all of its thrust, move it down until its top stays under the surface, waves included"),
            SurfaceZoneKind::Fan => {
                let (fluid, share) = if under >= 0.5 { ("water", under) } else { ("air", 1.0 - under) };
                Issue::warning(
                    node,
                    format!(
                        "fan \"{}\" {span}: it pushes only on the {fluid}, which fills {:.0} % of its height at the start, and gives that much less of its pressure rise",
                        z.zone,
                        100.0 * share
                    ),
                )
                .hint("move the fan clear of the surface, all in the fluid it should drive")
            }
            SurfaceZoneKind::Vegetation => Issue::info(
                node,
                format!("the plants of zone \"{}\" {}: they hold back the water and the wind, each by its own density, and their force is the sum", z.zone, span.replacen("reaches", "reach", 1)),
            ),
            SurfaceZoneKind::Porous | SurfaceZoneKind::Net => {
                let what = if z.kind == SurfaceZoneKind::Net { "net" } else { "porous zone" };
                Issue::info(
                    node,
                    format!(
                        "{what} \"{}\" {span}: the water and the air in its cells each take its resistance with their own density and viscosity, so its part in the air holds the air back as the {what} holds the wind; its force is the sum",
                        z.zone
                    ),
                )
            }
        };
        v.push(issue.rule("bp.free_surface.zone_crossing"));
    }
}

/// Surface tension: needed, negligible, the cells across the radius it shapes, the capillary
/// time step.
fn surface_tension(st: &SurfaceTensionFacts, v: &mut Vec<Issue>) {
    if !(st.sigma > 0.0) {
        // not known for this pair of fluids: the set-up check asks for it
        return;
    }
    let node = NodePath::new(&["physics", &st.physics, "surface_tension"]);
    let known: Vec<(&str, f64)> = [("Weber", st.weber()), ("Bond", st.bond())].into_iter().filter_map(|(n, x)| Some((n, x?))).collect();
    let numbers = || {
        let mut s: Vec<String> = known.iter().map(|(n, x)| format!("the {n} number is {}", short(*x))).collect();
        if let Some(ca) = st.capillary() {
            s.push(format!("the capillary number {}", short(ca)));
        }
        s.join(", ")
    };
    let at = st.length.map(|l| format!("at the part's smallest size, {},", written(l, "m", short))).unwrap_or_default();
    let largest = known.iter().map(|x| x.1).fold(f64::NEG_INFINITY, f64::max);
    let smallest = known.iter().map(|x| x.1).fold(f64::INFINITY, f64::min);
    if !st.on {
        if !known.is_empty() && largest < MATTERS_BELOW {
            v.push(
                Issue::warning(
                    NodePath::new(&["physics", &st.physics]),
                    format!(
                        "{at} {}: surface tension is as strong here as what drives the flow, and the run leaves it out (σ of the liquid against the gas: {} N/m)",
                        numbers(),
                        short(st.sigma)
                    ),
                )
                .rule("bp.surface_tension.needed")
                .fix("Switch surface tension on", "surface_tension.set", json!({"physics": st.physics, "surface_tension": {}})),
            );
        }
        return;
    }
    if !known.is_empty() && smallest > NEGLIGIBLE_ABOVE {
        v.push(
            Issue::info(
                node.clone(),
                format!("{at} {}: surface tension hardly changes this flow, and its capillary time-step limit can still force short time steps on fine cells", numbers()),
            )
            .rule("bp.surface_tension.negligible")
            .fix("Switch surface tension off", "surface_tension.set", json!({"physics": st.physics, "surface_tension": null})),
        );
        return;
    }
    let Some(cell) = st.cell.filter(|c| *c > 0.0) else {
        return;
    };
    // the radii it shapes that the case shows: the capillary length (a meniscus, a drop that
    // gravity flattens) and half the part's smallest size
    let radii: Vec<(String, f64)> = [
        st.capillary_length().map(|l| (format!("the capillary length, {}", written(l, "m", short)), l)),
        st.length.map(|l| (format!("half the part's smallest size, {}", written(0.5 * l, "m", short)), 0.5 * l)),
    ]
    .into_iter()
    .flatten()
    .collect();
    if let Some((what, r)) = radii.into_iter().min_by(|a, b| a.1.total_cmp(&b.1)) {
        let n = r / cell;
        if n < CELLS_PER_RADIUS {
            v.push(
                Issue::warning(
                    node.clone(),
                    format!(
                        "the cells at the free surface are {}: {:.1} across {what}, the smallest radius surface tension shapes here; its curvature wants about {CELLS_PER_RADIUS:.0} to 20 cells across a radius",
                        written(cell, "m", short),
                        n
                    ),
                )
                .rule("bp.surface_tension.cells")
                .hint(format!("refine the cells at the free surface to {} or finer", written(r / CELLS_PER_RADIUS, "m", short))),
            );
        }
    }
    if let Some(dt) = st.dt {
        let limit = fluidcraft_case::surface_tension::capillary_time_step(st.rho_liquid, st.rho_gas, cell, st.sigma);
        if dt > limit {
            v.push(
                Issue::warning(
                    NodePath::from("solver/time step"),
                    format!(
                        "the time step, {} s, is above the capillary limit of cells of {} at the free surface, {} s: the shortest capillary waves grow from step to step and the surface breaks up into noise",
                        short(dt),
                        written(cell, "m", short),
                        short(limit)
                    ),
                )
                .rule("bp.surface_tension.time_step")
                .fix("Let FluidCraft choose the time step", "value.reset", json!({"node": format!("physics/{}", st.physics), "field": "time_step"})),
            );
        }
    }
}
