// SPDX-License-Identifier: AGPL-3.0-or-later
//! The template for the wind on a building. The building is turned so that the wind runs along +X. It
//! stands on ground as rough as the land around it, in a wind that grows with the height over that
//! ground, with the room around it that the guidelines for such simulations ask for (COST Action 732,
//! Franke et al. 2007: [`WindOnBuilding::domain`]).

use super::{import, part_box, picture, region, stands, step};
use crate::changes::with_unit;
use crate::commands::{bad, within, ApiError};
use crate::labels::num;
use crate::session::Session;
use crate::site::bearing;
use fluidcraft::buildings::turn_into_wind;
use fluidcraft::model::WindOnBuilding;
use fluidcraft_case::wind::WindProfile;
use serde_json::json;

/// The side of the domain that is the ground.
const GROUND: &str = "domain/z-";

pub(super) fn set_up(s: &mut Session, b: &WindOnBuilding) -> Result<Vec<String>, ApiError> {
    within("speed", b.speed, 1e-6, 1e4)?;
    within("wind_from", b.wind_from, -360.0, 360.0)?;
    let from = b.wind_from.unwrap_or(WindOnBuilding::WEST);
    let turn = turn_into_wind(from);
    let (name, unit) = import(s, &b.part, b.scale, WindOnBuilding::LARGEST, turn)?;
    let (lo, hi) = part_box(s)?;
    let size = [0, 1, 2].map(|a| hi[a] - lo[a]);
    let mut notes: Vec<String> = unit.into_iter().collect();
    notes.push(stands(&name, (lo, hi), "the wind"));
    if turn != 0.0 {
        notes.push(format!("it is turned by {}° about the vertical axis, so that the wind from {} runs along +X", num(turn), bearing(from)));
    }

    // the ground, a boundary of its own under the building, and room for the wind around it
    let region = region(s)?;
    step(s, "region.set", json!({"name": region, "domain": WindOnBuilding::domain(size)}))?;
    let of = s.case.setup.regions.by_name(&region).ok_or_else(|| bad("the case has no region"))?;
    let sides = of.boundaries.iter().find(|b| b.surfaces.iter().any(|x| x == GROUND)).ok_or_else(|| bad("the tunnel has no floor"))?;
    let (sides, rest) = (sides.name.clone(), sides.surfaces.iter().filter(|x| *x != GROUND).cloned().collect::<Vec<_>>());
    let inlet = of.main_inlet().map(|b| b.name.clone()).ok_or_else(|| bad("the tunnel has no inlet"))?;
    let walls: Vec<String> = of.boundaries.iter().filter(|b| b.surfaces.iter().any(|x| x.starts_with(&format!("{name}/")))).map(|b| b.name.clone()).collect();
    step(s, "boundary.set", json!({"region": region, "name": sides, "surfaces": rest}))?;
    step(s, "boundary.add", json!({"region": region, "boundary": {"name": "Ground", "surfaces": [GROUND], "type": "wall"}}))?;
    let wind = WindProfile { roughness_length: b.land.unwrap_or(WindOnBuilding::LAND).roughness_length(), ..WindProfile::default() };
    step(s, "boundary.roughness", json!({"region": region, "name": "Ground", "roughness": {"type": "roughness_length", "length": wind.roughness_length}}))?;
    step(s, "boundary.wind", json!({"region": region, "name": inlet, "wind": wind}))?;
    // (else the run has far too much wind near the ground, and the friction there takes hundreds of iterations to stop it)
    step(s, "region.initial", json!({"region": region, "initial": {"type": "from_inlets"}}))?;
    let speed = b.speed.unwrap_or(WindOnBuilding::SPEED);
    let high = wind.reference_height;
    notes.push(format!(
        "the wind is {} {} above the ground and {} {} above it",
        with_unit(speed, "m/s"),
        with_unit(high, "m"),
        with_unit(wind.speed(speed, 2.0), "m/s"),
        with_unit(2.0, "m")
    ));

    // what tips the building over, and what its walls and roof must bear
    let foot = [0.5 * (lo[0] + hi[0]), 0.5 * (lo[1] + hi[1]), lo[2]];
    step(s, "report.add", json!({"report": {"name": "Overturning moment", "type": "moment", "axis": [0.0, 1.0, 0.0], "about": foot}}))?;
    for (what, statistic) in [("Highest pressure on", "maximum"), ("Strongest suction on", "minimum")] {
        step(s, "report.add", json!({"report": {"name": format!("{what} {name}"), "type": "surface", "statistic": statistic, "field": "Pressure", "parts": walls}}))?;
    }
    picture(s, &name, "Pressure", "blue_red", None)?;
    step(s, "case.level", json!({"level": "standard"}))?;
    Ok(notes)
}
