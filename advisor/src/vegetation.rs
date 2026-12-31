// SPDX-License-Identifier: AGPL-3.0-or-later
//! Advice on trees and other vegetation in the wind: a solver that leaves them out, the room
//! around them, cells across a crown, a turbulence model that takes only their drag, more leaves
//! than plants carry, a drag coefficient given with the ½, more cooling than the sun pays for.
//! The catalog entries are in `rules.rs` (`bp.vegetation.*`).

use crate::{Facts, SolverKind};
use fluidcraft_case::setup::{Domain, DomainUnit, Time, Turbulence, AXIS_SIDES};
use fluidcraft_case::units::written;
use fluidcraft_case::{Issue, NodePath};
use serde::{Deserialize, Serialize};
use serde_json::json;

/// A vegetation zone of a region, as the advisor sees it.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct VegetationFacts {
    /// Region and zone (tree node `regions/<region>/zones/<zone>`).
    pub region: String,
    pub zone: String,
    /// Physics name (tree node `physics/<name>`) and its turbulence model.
    pub physics: String,
    pub turbulence: Turbulence,
    /// The leaf area density (m²/m³, the zone's mean) the run takes, and the leaf area over each
    /// square metre of ground it gives (m²/m²).
    pub density: f64,
    pub leaf_area_index: f64,
    /// The leaves' drag coefficient (without the ½) the run takes.
    pub drag: f64,
    /// Whether the plants' turbulence is asked for (not the drag alone).
    pub makes_turbulence: bool,
    /// Heat the leaves take from the air over each square metre of ground, W/m².
    pub cooling: f64,
    /// The zone's height and its smallest size, m.
    pub height: f64,
    pub across: f64,
    /// The cell size the mesh plan gives at the zone, m (None: not known before meshing).
    pub cell: Option<f64>,
    /// The room between the zone and the sides of the box the mesh fills (None: not known, or no
    /// wind comes in through an inlet).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub room: Option<RoomFacts>,
    /// The zone as the case has it (without provenance), for fixes (`zone.set`).
    pub zone_json: serde_json::Value,
    /// The solver of the case when it leaves vegetation out ("the density-based solver"); None
    /// when the plants act.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub ignored_by: Option<String>,
}

/// The room between a vegetation zone and the sides of the mesh's box around the part. Sides are
/// in the order −X, +X, −Y, +Y, −Z, +Z.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct RoomFacts {
    /// Free length from the zone to each side, m: 0 or less where the zone reaches it.
    pub to: [f64; 6],
    /// The size the wind has to get past, m: the height of the plants' tops over the floor, or
    /// the zone's width across the wind where that is less.
    pub size: f64,
    /// The side the wind comes in through, and the floor.
    pub inlet: usize,
    pub floor: usize,
    /// The box's free lengths around the part, m, for a fix.
    pub around: [f64; 6],
}

/// The least room for the wind to turn aside, in the size of the plants: from them to the inlet,
/// the sides and the top. A shelter belt on the ground takes 7 % more force with four heights to
/// each of them than in the open, 12 % more with three and 21 % with two
/// (docs/models/vegetation.md).
pub const LEAST_ROOM: f64 = 4.0;

/// The room a fix gives, in the size of the plants: the five heights of COST Action 732, 4 % more
/// force than in the open.
pub const GOOD_ROOM: f64 = 5.0;

/// Cells across a crown at least. A cylinder of leaves in a uniform wind, its axis across the
/// wind and shifted against the cells: with four cells across, its drag lies within 3 % of a
/// mesh three times finer at C_d a D = 1 and within 12 % at C_d a D = 5, with two within 6 % and
/// 28 % (docs/models/vegetation.md).
pub const MIN_CELLS_ACROSS: f64 = 4.0;

/// The leaf area over the ground of the forests and crops canopy models are checked against is 2
/// to 10 m²/m² (Katul et al. 2004); above this a zone holds more leaves than plants carry.
pub const MOST_LEAF_AREA: f64 = 12.0;

/// The leaf area index a fix gives a zone with too many leaves: a dense broadleaved tree.
const DENSE_TREE: f64 = 5.0;

/// Drag coefficients above this look like ones given with the ½ in front, twice as large: field
/// studies find 0.1 to 0.3 without it (Majumdar et al. 2024, Table A.2).
pub const MOST_DRAG: f64 = 0.4;

/// The sun's heat on level ground on a clear summer day at noon, W/m²: about what the leaves can
/// turn into vapour, and so take from the air.
pub const SUN: f64 = 1000.0;

fn node(p: &VegetationFacts) -> NodePath {
    NodePath::new(&["regions", &p.region, "zones", &p.zone])
}

fn short(x: f64) -> String {
    if x != 0.0 && x.abs() < 0.1 {
        format!("{x:.3}")
    } else {
        format!("{}", (x * 100.0).round() / 100.0)
    }
}

/// `p`'s zone with the model's setting `key` at `value`.
fn with_model(p: &VegetationFacts, key: &str, value: serde_json::Value) -> serde_json::Value {
    let mut z = p.zone_json.clone();
    z["model"][key] = value;
    json!({"region": p.region, "zone": z})
}

/// Every finding on vegetation.
pub(crate) fn rules(f: &Facts, v: &mut Vec<Issue>) {
    // the lattice makes the plants' eddies itself, and has no heat
    let lattice = f.solver == SolverKind::Lbm;
    room(f, v);
    for p in &f.vegetation {
        if let Some(who) = &p.ignored_by {
            let time = if f.physics.as_ref().is_some_and(|x| x.time == Time::Transient) { "transient" } else { "steady" };
            v.push(
                Issue::warning(
                    node(p),
                    format!("the plants of zone \"{}\" have no effect in this run: {who} leaves vegetation out; it acts in runs of the pressure-based finite-volume solver and the lattice Boltzmann solver", p.zone),
                )
                .rule("bp.vegetation.solver")
                .fix("Use the finite-volume method", "solver.set", json!({"method": {"method": "fv_rans", "time": time}})),
            );
            continue;
        }
        cells_across(p, lattice, v);
        if !lattice {
            turbulence(p, v);
        }
        leaves(p, v);
        if p.drag > MOST_DRAG {
            v.push(
                Issue::info(
                    node(p),
                    format!(
                        "the leaves of zone \"{}\" have a drag coefficient of {}, more than the 0.1 to 0.3 that field studies find: it is the C_d of F = ρ C_d a u² without the ½, so halve one that was given with it",
                        p.zone,
                        short(p.drag)
                    ),
                )
                .rule("bp.vegetation.drag")
                .fix("Halve it", "zone.set", with_model(p, "drag", json!(0.5 * p.drag))),
            );
        }
        if p.cooling > SUN && !lattice {
            v.push(
                Issue::info(
                    node(p),
                    format!(
                        "zone \"{}\" takes {:.0} W from the air over each square metre of ground, more than the sun gives on a clear summer day (about {SUN:.0} W/m²), and the leaves need that heat to turn water into vapour: check the cooling, which is per cubic metre of the zone",
                        p.zone, p.cooling
                    ),
                )
                .rule("bp.vegetation.cooling"),
            );
        }
    }
}

/// Plants close to the inlet, a side or the top: the wind cannot turn aside for them as it does
/// in the open. One finding for the region, whose fix gives each of its zones room.
fn room(f: &Facts, v: &mut Vec<Issue>) {
    // the zone with the least room for its size, the side it is short to and how short
    let mut worst: Option<(&VegetationFacts, &RoomFacts, usize, f64)> = None;
    let mut around: Option<[f64; 6]> = None;
    let mut zones = 0;
    for p in f.vegetation.iter().filter(|p| p.ignored_by.is_none()) {
        let Some(r) = p.room.as_ref().filter(|r| r.size > 0.0) else { continue };
        // plants up to a side go on behind it: a forest, or a row of trees in a slice
        let open = |i: &usize| r.to[*i] > 0.05 * r.size;
        let beside: Vec<usize> = (0..6).filter(|&i| i / 2 != r.inlet / 2 && i != r.floor).filter(open).collect();
        if beside.is_empty() {
            // across the whole of a channel: there is no way round them to take
            continue;
        }
        let sides: Vec<usize> = std::iter::once(r.inlet).filter(open).chain(beside).collect();
        let Some((i, have)) = sides.iter().map(|&i| (i, r.to[i] / r.size)).min_by(|a, b| a.1.total_cmp(&b.1)).filter(|s| s.1 < LEAST_ROOM) else { continue };
        zones += 1;
        if worst.is_none_or(|w| have < w.3) {
            worst = Some((p, r, i, have));
        }
        let a = around.get_or_insert(r.around);
        for i in sides {
            // to a tenth of a metre, so that it reads well in the domain's panel
            a[i] = a[i].max(((r.around[i] + GOOD_ROOM * r.size - r.to[i]) * 10.0).ceil() / 10.0);
        }
    }
    let (Some((p, r, i, have)), Some(sides)) = (worst, around) else { return };
    let (side, size) = (AXIS_SIDES[i], written(r.size, "m", short));
    let mut text = if i == r.inlet {
        format!("the plants of zone \"{}\" stand {} from the inlet ({side}), {} times their size of {size}: the inlet holds the wind straight there, so more of it blows through them than would in the open", p.zone, written(r.to[i], "m", short), short(have))
    } else {
        format!("the plants of zone \"{}\" stand {} from the {side} side of the domain, {} times their size of {size}: the wind that turns aside for them is squeezed there, so more of it blows through them than would in the open", p.zone, written(r.to[i], "m", short), short(have))
    };
    if zones > 1 {
        text += &format!("; {} more {} too little room", zones - 1, if zones == 2 { "zone has" } else { "zones have" });
    }
    let node = NodePath::new(&["regions", &p.region]);
    let domain = Domain { unit: DomainUnit::Metres, ..Domain::part_lengths(sides) };
    v.push(
        // a sixth or more in the force on them
        if have < 2.5 { Issue::warning(node, text) } else { Issue::info(node, text) }
            .rule("bp.vegetation.room")
            .fix(format!("Give them {GOOD_ROOM:.0} times their size"), "region.set", json!({"name": p.region, "domain": domain})),
    );
}

fn cells_across(p: &VegetationFacts, lattice: bool, v: &mut Vec<Issue>) {
    let Some(cell) = p.cell.filter(|c| *c > 0.0) else { return };
    let n = p.across / cell;
    if n >= MIN_CELLS_ACROSS {
        return;
    }
    let text = format!(
        "zone \"{}\" is {} across at its narrowest, {n:.1} cells of {}: the plants keep all of their leaves, but the wind behind them comes out right only with about {MIN_CELLS_ACROSS:.0} cells across",
        p.zone,
        written(p.across, "m", short),
        written(cell, "m", short)
    );
    // a row of plants thinner than two cells is no more than a rough windbreak
    let issue = if n < 2.0 { Issue::warning(node(p), text) } else { Issue::info(node(p), text) }.rule("bp.vegetation.cells_across");
    if lattice {
        // (its cells follow from the parts, and a zone does not refine them)
        v.push(issue.hint("Take more cells across the part, or bring the plants into the refinement boxes around it with a longer wake."));
        return;
    }
    let mut z = p.zone_json.clone();
    z["refine"] = json!({"size": p.across / MIN_CELLS_ACROSS});
    v.push(issue.fix(format!("Refine the mesh to {} in it", written(p.across / MIN_CELLS_ACROSS, "m", short)), "zone.set", json!({"region": p.region, "zone": z})));
}

/// A model without the terms for the turbulence plants make. A large-eddy simulation makes the
/// eddies itself, which is as it should be.
fn turbulence(p: &VegetationFacts, v: &mut Vec<Issue>) {
    if !p.makes_turbulence || takes_the_terms(p.turbulence) || p.turbulence.is_scale_resolving() {
        return;
    }
    let what = match p.turbulence {
        Turbulence::Laminar | Turbulence::Inviscid => "a laminar flow has no turbulence for them to stir up".to_string(),
        t => format!("{} has no terms for the turbulence they make", t.label()),
    };
    v.push(
        Issue::info(
            node(p),
            format!("the plants of zone \"{}\" only hold the wind back in this run: {what}. Behind trees that turbulence is what mixes the wind back in; the k-ε and k-ω models take it", p.zone),
        )
        .rule("bp.vegetation.turbulence")
        .fix("Use k-ω SST", "physics.set", json!({"name": p.physics, "turbulence": Turbulence::KOmegaSst.id()})),
    );
}

/// Whether the solver adds the plants' terms to turbulence model `t` (fv/src/vegetation.rs).
pub fn takes_the_terms(t: Turbulence) -> bool {
    matches!(
        t,
        Turbulence::KOmegaSst
            | Turbulence::KOmegaSstGamma
            | Turbulence::KOmegaSstGammaReTheta
            | Turbulence::StandardKEpsilon
            | Turbulence::RngKEpsilon
            | Turbulence::RealizableKEpsilon
            | Turbulence::KOmega
            | Turbulence::KOmegaEarsm
    )
}

fn leaves(p: &VegetationFacts, v: &mut Vec<Issue>) {
    if p.leaf_area_index <= MOST_LEAF_AREA || p.height <= 5.0 {
        // hedges and shrubs are dense and low: a metre of box hedge holds ten square metres
        return;
    }
    let density = p.density * DENSE_TREE / p.leaf_area_index;
    v.push(
        Issue::info(
            node(p),
            format!(
                "zone \"{}\" holds {:.0} m² of leaves over each square metre of ground ({} m²/m³ over {} of height), more than forests and trees carry (about 2 to 10): divide the plant's leaf area index by the height of its crown to get the leaf area density",
                p.zone,
                p.leaf_area_index,
                short(p.density),
                written(p.height, "m", short)
            ),
        )
        .rule("bp.vegetation.leaf_area")
        .fix(format!("Give it {DENSE_TREE:.0} m² of leaves over each square metre"), "zone.set", with_model(p, "leaf_area_density", json!((density * 1e3).round() / 1e3))),
    );
}
