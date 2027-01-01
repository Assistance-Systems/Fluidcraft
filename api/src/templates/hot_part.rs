// SPDX-License-Identifier: AGPL-3.0-or-later
//! The template for a part that makes heat in a stream of air or water: the part is a solid that
//! conducts its heat, the flow takes it away from the surface, and the answer is how hot the part
//! gets. The run goes on until that has settled ([`fluidcraft::case::Case::headline_report`]).
//! Where nothing blows (a speed of 0) the box round the part is open, and the air or water rises
//! past it by the part's own warmth.

use super::{import, picture, region, step};
use crate::commands::{bad, within, ApiError};
use crate::session::Session;
use fluidcraft::case::Report;
use fluidcraft::model::{HotPart, WindTunnel};
use fluidcraft_case::solid::{library, library_material};
use fluidcraft_case::units::{self, Dim};
use serde_json::json;

/// The room round a part where nothing blows, in part lengths towards −X, +X, −Y, +Y, −Z and +Z. It counts for little: a plate
/// of 10 W got to 56.7, 56.7 and 57.3 °C in rooms of one, two and three lengths, and twice that over it.
const ROOM: [f64; 6] = [3.0, 3.0, 3.0, 3.0, 3.0, 6.0];

pub(super) fn set_up(s: &mut Session, h: &HotPart) -> Result<Vec<String>, ApiError> {
    within("speed", h.speed.filter(|_| !h.is_still()), 1e-6, 1e4)?;
    within("heat", h.heat, 1e-9, 1e12)?;
    within("temperature", h.temperature, 1.0, 5000.0)?;
    if let Some(f) = h.fluid.as_deref().filter(|f| WindTunnel::fluid_properties(f).is_none()) {
        return Err(bad(format!("fluid \"{f}\" is not one of the template's: give \"Air\", \"Water\" or \"Sea water\"")));
    }
    let material = h.material.as_deref().unwrap_or(HotPart::MATERIAL);
    let material = library_material(material).map(|m| m.name).ok_or_else(|| {
        let all: Vec<String> = library().iter().map(|m| format!("\"{}\"", m.name)).collect();
        bad(format!("material \"{material}\" is not one of the template's: give one of {}", all.join(", ")))
    })?;
    let (name, unit) = import(s, &h.part, h.scale, HotPart::LARGEST, 0.0)?;
    let of_it = super::part_box(s)?;

    // the flow carries heat, and the part makes it
    let of = region(s)?;
    let physics = s.case.setup.regions.by_name(&of).map(|r| r.physics.clone()).ok_or_else(|| bad("the case has no region"))?;
    let warmth = json!({"initial_temperature": h.temperature.unwrap_or(HotPart::TEMPERATURE), "buoyancy": h.is_still()});
    step(s, "energy.set", json!({"physics": physics, "energy": warmth}))?;
    let heat = json!({"type": "total", "value": h.heat.unwrap_or(HotPart::HEAT)});
    step(s, "solid.add", json!({"solid": {"name": name, "shape": {"type": "part", "part": name}, "material": material, "heat_source": heat}}))?;

    if h.is_still() {
        nothing_blows(s, &of)?;
    }

    // how hot it gets, in the unit people read a temperature in unless they prefer another
    let degrees = units::preferred_for(Dim::TEMPERATURE).is_none().then_some("°C");
    let hottest = Report { display_unit: degrees.map(String::from), ..Report::highest_temperature(&name) };
    let plot = json!({"type": "monitor", "name": "Temperature monitor", "reports": [hottest.name]});
    step(s, "report.add", json!({ "report": hottest }))?;
    // its plot stands first: whether the run is over is seen there
    step(s, "plot.add", plot)?;
    let before = s.case.monitors.len().saturating_sub(1);
    step(s, "object.move", json!({"kind": "monitor", "name": "Temperature monitor", "by": -(before as i64)}))?;
    picture(s, &name, "Temperature", "plasma", degrees)?;
    step(s, "case.level", json!({"level": "standard"}))?;
    let how = if h.is_still() {
        format!(
            "{}; nothing blows, and what its warmth sets in motion rises along +Z and leaves through the top of the box: turn the part when it should stand another way",
            super::stands_still(&name, of_it)
        )
    } else {
        format!("{}; turn the part when it should meet the flow another way", super::stands(&name, of_it, "the flow"))
    };
    Ok(unit.into_iter().chain([how]).collect())
}

/// The box round the parts opens on all sides ([`fluidcraft_case::setup::Region::open`]): what is warm leaves through its top, and
/// the air or water it takes along follows through the sides and the floor. It is [`ROOM`] wide, and the speed that stands for the
/// flow is about that of what rises.
fn nothing_blows(s: &mut Session, region: &str) -> Result<(), ApiError> {
    step(s, "region.open", json!({ "region": region }))?;
    let [x_min, x_max, y_min, y_max, z_min, z_max] = ROOM;
    step(s, "region.set", json!({"name": region, "domain": {"x_min": x_min, "x_max": x_max, "y_min": y_min, "y_max": y_max, "z_min": z_min, "z_max": z_max}}))?;
    if let Some(rising) = crate::warmth::in_still_fluid(&s.case) {
        let digits = 10f64.powf(1.0 - rising.speed.log10().floor());
        s.case.tunnel.speed = (rising.speed * digits).round() / digits;
    }
    Ok(())
}
