// SPDX-License-Identifier: AGPL-3.0-or-later
//! The rules for ventilation and comfort results (`bp.ventilation.*`, `bp.comfort.*`): the
//! solver that computes them, buoyancy in rooms, the ranges in which PMV holds (ISO 7730), the
//! occupied zone the results are judged in (EN 16798-3, ASHRAE 55), the walls that heat or
//! cool the room, and a transient run's age of air that is still building up. Thermal
//! radiation in rooms is the radiation rules' (`bp.radiation.needed`), and the first cells' y+
//! the mesh rules' (`bp.mesh.wall_y_plus`).

use crate::{Facts, SolverKind};
use fluidcraft_case::comfort::{range, ZERO_CELSIUS};
use fluidcraft_case::setup::{WallTreatment, STANDARD_GRAVITY};
use fluidcraft_case::units::{self, In};
use fluidcraft_case::ventilation::{OccupiedZone, RadiantTemperature, Ventilation};
use fluidcraft_case::{Issue, NodePath};
use serde::{Deserialize, Serialize};
use serde_json::json;

/// The ventilation and comfort results of the physics the flow is in, and what they depend on.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct VentilationFacts {
    /// Physics name (tree node `physics/<name>/ventilation`).
    pub physics: String,
    /// The settings as set.
    pub settings: Ventilation,
    /// Heat is on (the energy equation), and with it buoyancy.
    pub energy: bool,
    pub buoyancy: bool,
    pub gravity: bool,
    /// The temperature the room starts at, K (None without heat).
    pub start_temperature: Option<f64>,
    /// Walls held at a temperature or heated by a heat flux: (region, boundary).
    pub heated_walls: Vec<(String, String)>,
    pub transient: bool,
    /// The latest run of this setup: its simulated time and the volume-mean age of air at its
    /// end, s (None without a run, or without the age).
    #[serde(default)]
    pub age_at_end: Option<(f64, f64)>,
}

pub(crate) fn rules(f: &Facts, v: &mut Vec<Issue>) {
    let Some(x) = &f.ventilation else { return };
    let node = NodePath::new(&["physics", &x.physics, "ventilation"]);
    if f.solver == SolverKind::Lbm {
        v.push(
            Issue::warning(node, "the lattice Boltzmann method computes the flow alone: the age of air, comfort and humidity are worked out by the finite-volume method")
                .rule("bp.ventilation.ignored_by_lbm")
                .fix("Use the finite-volume method", "solver.set", json!({"method": {"method": "fv_rans", "time": "steady"}})),
        );
        return;
    }
    buoyancy(f, x, &node, v);
    validity(x, &node, v);
    occupied_zone(x, &node, v);
    heated_walls(f, x, v);
    age_developing(x, &node, v);
}

/// Heat on but buoyancy off (or gravity off): the room air moves as if its temperature did
/// not matter. Quiet when the heat rules already said so (`bp.heat.buoyancy_off`).
fn buoyancy(f: &Facts, x: &VentilationFacts, node: &NodePath, v: &mut Vec<Issue>) {
    if !x.energy || (x.buoyancy && x.gravity) || v.iter().any(|i| i.rule == "bp.heat.buoyancy_off")
    {
        return;
    }
    let spread = f
        .heat
        .as_ref()
        .and_then(|h| h.t_range)
        .is_some_and(|(lo, hi)| hi - lo > 0.5);
    let what = if x.gravity {
        "buoyancy is off"
    } else {
        "gravity is off, so nothing has weight"
    };
    let text = format!(
        "{what}: warm air rising from people, equipment and heaters and cold air falling from windows and cool supply jets move the air of rooms, so the age of air, the draught and the comfort come from a flow without them"
    );
    let i = if spread || !x.heated_walls.is_empty() || x.settings.comfort.is_some() {
        Issue::warning(node.clone(), text)
    } else {
        Issue::info(node.clone(), text)
    };
    let i = i.rule("bp.ventilation.buoyancy");
    let energy = f.heat.as_ref().and_then(|h| h.energy.clone());
    v.push(match energy {
        Some(mut e) if x.gravity => {
            e.buoyancy = true;
            i.fix(
                "Switch buoyancy on",
                "energy.set",
                json!({"physics": x.physics, "energy": e}),
            )
        }
        _ if !x.gravity => i.fix(
            "Switch gravity on",
            "physics.set",
            json!({"name": x.physics, "gravity": STANDARD_GRAVITY}),
        ),
        _ => i,
    });
}

/// Occupants and a room outside the ranges in which ISO 7730 gives PMV.
fn validity(x: &VentilationFacts, node: &NodePath, v: &mut Vec<Issue>) {
    let Some(c) = &x.settings.comfort else { return };
    let cnode = node.child("comfort");
    let outside = |a: f64, (lo, hi): (f64, f64)| a < lo || a > hi;
    let mut wrong = vec![];
    if outside(c.metabolic_rate, range::MET) {
        wrong.push(format!(
            "{} met (PMV is made for {} to {} met)",
            c.metabolic_rate,
            range::MET.0,
            range::MET.1
        ));
    }
    if outside(c.clothing, range::CLO) {
        wrong.push(format!(
            "{} clo (made for {} to {} clo)",
            c.clothing,
            range::CLO.0,
            range::CLO.1
        ));
    }
    if !wrong.is_empty() {
        v.push(
            Issue::warning(cnode.clone(), format!("the occupants are set to {}: beyond ISO 7730's ranges PMV and PPD extrapolate Fanger's heat balance, and the numbers are not the standard's", wrong.join(" and ")))
                .rule("bp.comfort.validity")
                .hint("for hot or very active conditions use a heat-stress index (ISO 7933), for naturally ventilated rooms the adaptive model (ASHRAE 55, EN 16798-1)"),
        );
    }
    let mut temps = vec![];
    if let Some(t) = x
        .start_temperature
        .map(|t| t - ZERO_CELSIUS)
        .filter(|t| outside(*t, range::AIR_TEMPERATURE))
    {
        temps.push(format!(
            "the room starts at {:.1} (PMV holds for air at {})",
            In(t, "°C"),
            units::range(range::AIR_TEMPERATURE.0, "to", range::AIR_TEMPERATURE.1, "°C", |x| x.to_string())
        ));
    }
    if let RadiantTemperature::Fixed { value } = c.radiant_temperature {
        let t = value - ZERO_CELSIUS;
        if outside(t, range::RADIANT_TEMPERATURE) {
            temps.push(format!(
                "the mean radiant temperature is fixed at {:.1} (PMV holds for {})",
                In(t, "°C"),
                units::range(range::RADIANT_TEMPERATURE.0, "to", range::RADIANT_TEMPERATURE.1, "°C", |x| x.to_string())
            ));
        }
    }
    if !temps.is_empty() {
        v.push(
            Issue::info(cnode, format!("{}: the run's notes say how much of the occupied zone ends up outside ISO 7730's ranges", temps.join("; ")))
                .rule("bp.comfort.validity"),
        );
    }
}

/// Comfort or a contaminant judged over the whole region where a room has an occupied zone.
fn occupied_zone(x: &VentilationFacts, node: &NodePath, v: &mut Vec<Issue>) {
    let s = &x.settings;
    if s.occupied_zone != OccupiedZone::WholeRegion
        || !x.gravity
        || (s.comfort.is_none() && s.contaminant.is_none())
    {
        return;
    }
    let zone = OccupiedZone::room();
    v.push(
        Issue::info(
            node.child("occupied_zone"),
            "the comfort and removal results are averaged over the whole region, supply jets, ceiling and walls included; the standards judge the occupied zone, up to 1.8 m above the floor (1.1 m for seated people) and 0.5 to 1 m from the walls",
        )
        .rule("bp.ventilation.occupied_zone")
        .fix(format!("Use the occupied zone of a room ({})", zone.label()), "occupied_zone.set", json!({"physics": x.physics, "zone": zone}))
        .hint("windows and doors: EN 16798-3 and ASHRAE 55 keep 1 m from them; a box zone can do that"),
    );
}

/// Walls that heat or cool the room under all y+ on a mesh too coarse to resolve them: the
/// slow, buoyant boundary layers of rooms are not a log law's. Wall functions have the heat
/// rules' advice (`bp.heat.wall_functions`); the y+ the next run reaches, the mesh rules'.
fn heated_walls(f: &Facts, x: &VentilationFacts, v: &mut Vec<Issue>) {
    let Some(p) = &f.physics else { return };
    let Some((region, wall)) = x.heated_walls.first() else {
        return;
    };
    if !x.energy || !p.turbulence.is_rans() || p.wall_treatment != WallTreatment::AllYPlus {
        return;
    }
    let Some(y) = f
        .run
        .as_ref()
        .and_then(|r| r.wall_y_plus.as_ref())
        .filter(|y| y.median > 5.0)
    else {
        return;
    };
    let more = match x.heated_walls.len() {
        1 => String::new(),
        n => format!(" and {} more", n - 1),
    };
    v.push(
        Issue::info(
            NodePath::new(&["regions", region, wall]),
            format!(
                "\"{wall}\"{more} heats or cools the room through a slow, buoyant boundary layer, and the first cells sit at a median y+ of {:.1}: all y+ then falls back on a wall law made for forced flow, so the heat it passes, the cold down-draught from a window and the comfort and condensation results with them are uncertain",
                y.median
            ),
        )
        .rule("bp.ventilation.heated_walls")
        .fix("Use low y+", "physics.set", json!({"name": p.name, "wall_treatment": WallTreatment::LowYPlus.id()}))
        .hint("then refine the prism layers at those walls to y+ ≈ 1; the y+ check after the next run says whether it is reached"),
    );
}

/// A transient run whose age of air is still building up: it starts from zero, and its mean
/// is still more than a third of the time run.
fn age_developing(x: &VentilationFacts, node: &NodePath, v: &mut Vec<Issue>) {
    let Some((t, mean)) = x.age_at_end else {
        return;
    };
    if !x.transient || !x.settings.age_of_air || !(t > 0.0 && mean > t / 3.0) {
        return;
    }
    v.push(
        Issue::warning(
            node.clone(),
            format!(
                "after {t:.0} s the room's mean age of air is {mean:.0} s, more than a third of the time run: the age starts from zero and is still building up (in a well-mixed room it reaches 95 % of its level after three nominal time constants), so the run's age, air change effectiveness and air exchange efficiency are too low"
            ),
        )
        .rule("bp.ventilation.age_developing")
        .hint(format!("run on until the mean age stops rising, at least {:.0} s in all, or take the age from a steady run", 3.0 * mean)),
    );
}
