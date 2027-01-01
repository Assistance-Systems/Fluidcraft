// SPDX-License-Identifier: AGPL-3.0-or-later
//! Let the wind of a case come from elsewhere (`case.set` `wind_from`): the parts and what stands
//! beside them turn ([`fluidcraft::site`]) and are made where they stand then, and the room that the
//! template gives a building follows the width it has in the new wind.

use crate::commands::{bad, keep_stl_part, run_inside, stl_part_placeable, ApiError};
use crate::session::Session;
use fluidcraft::geometry::{sub, V3};
use fluidcraft::model::WindOnBuilding;
use fluidcraft::parts::{is_planning, Part, Placement};
use fluidcraft_case::setup::Domain;
pub use fluidcraft_case::wind::{bearing, COMPASS};
use serde_json::json;
use std::path::Path;

/// Let the wind come from `from`, degrees clockwise from north. An error leaves the case as it was.
pub(crate) fn turn(s: &mut Session, from: f64) -> Result<(), ApiError> {
    if let Some(why) = s.case.wind_stays() {
        return Err(bad(why));
    }
    if s.case.wind_from() == Some(from.rem_euclid(360.0)) {
        return Ok(());
    }
    let was = (s.case.clone(), s.part.clone());
    turned(s, from).inspect_err(|_| (s.case, s.part) = was)
}

fn turned(s: &mut Session, from: f64) -> Result<(), ApiError> {
    // the case's one STL file becomes a part of its own, as where it is moved by hand
    if s.case.tunnel.parts.is_empty() && !s.case.tunnel.stl.as_os_str().is_empty() {
        stl_part_placeable(&s.case).map_err(bad)?;
        keep_stl_part(s)?;
    }
    let stands = s.part_box();
    let size = |(lo, hi): (V3, V3)| sub(hi, lo);
    let region = s.case.setup.regions.get(0).map(|r| (r.name.clone(), r.domain.clone()));
    let own_room = region.filter(|(_, d)| stands.is_some_and(|b| alike(d, &WindOnBuilding::domain(size(b)))));

    let middle = |(lo, hi): (V3, V3)| [0, 1, 2].map(|a| 0.5 * (lo[a] + hi[a]));
    let before = s.case.wind_from().unwrap_or_default();
    // a study's plan makes no part: it takes what stands there now for all of them
    let planned = stands.filter(|_| is_planning());
    let centre = |p: &Part| match planned {
        Some(b) => Ok(sub(middle(b), p.placement.translate)),
        None => Part { placement: Placement::default(), ..p.clone() }.surface(Path::new(".")).map(|made| middle(made.aabb())),
    };
    s.case.turn_to_wind_from(from, &centre).map_err(bad)?;
    let now = match planned {
        // no wider than the box round what stands there, turned
        Some(b) => {
            let ([w, d, h], (sin, cos)) = (size(b), (from - before).to_radians().sin_cos());
            Some([w * cos.abs() + d * sin.abs(), w * sin.abs() + d * cos.abs(), h])
        }
        None => {
            s.remake_part().map_err(bad)?;
            s.part_box().map(size)
        }
    };
    if let (Some((name, _)), Some(size)) = (own_room, now) {
        run_inside(s, "region.set", json!({"name": name, "domain": WindOnBuilding::domain(size)}))?;
    }
    Ok(())
}

/// Whether two domains are the same room, but for the rounding of a part that was turned.
fn alike(a: &Domain, b: &Domain) -> bool {
    let near = a.sides().iter().zip(b.sides()).all(|(x, y)| (x - y).abs() < 1e-6);
    near && (a.automatic, a.unit, a.fluid) == (b.automatic, b.unit, b.fluid)
}
