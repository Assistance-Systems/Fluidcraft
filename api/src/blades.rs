// SPDX-License-Identifier: AGPL-3.0-or-later
//! Rotor blade commands: start the blades of a propeller disk on its blade elements or of an
//! actuator line from a published rotor (`zone.blade_preset`). The blades are then edited with
//! `zone.set` like the rest of the zone ([`fluidcraft_case::blades`]).

use crate::commands::{cmd, ApiError, CommandSpec, Output};
use crate::session::Session;
use fluidcraft_case::blades::{preset, presets};
use fluidcraft_case::setup::{SetupEdit, ZoneShape};
use fluidcraft_case::zones::{DiskMode, ZoneModel};
use schemars::JsonSchema;
use serde::Deserialize;
use serde_json::json;

fn bad(m: impl Into<String>) -> ApiError {
    ApiError { code: "bad_params", message: m.into() }
}

pub fn commands() -> Vec<CommandSpec> {
    vec![cmd(
        "zone.blade_preset",
        false,
        "Set the blades of a rotor zone (a propeller disk, which then takes its thrust from its blade elements, or an actuator line) from a published rotor: its number of blades, rotor type, sections (r/R, chord/R, twist, aerofoil), the polars the report gives, its tip loss, hub radius and sense of rotation. The blade is scaled to the zone's radius, or the zone takes the rotor's own (full_size). Polars the report does not tabulate are left empty, named after the aerofoil, with where to find them: case.check lists them until they are typed in with zone.set.",
        blade_preset,
    )]
}

/// `zone.blade_preset`'s parameters.
#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct BladePreset {
    /// The region and the zone: a propeller disk or an actuator line in a cylinder.
    pub region: String,
    pub zone: String,
    /// The published rotor: "nrel_5mw" (the NREL offshore 5-MW reference wind turbine) or
    /// "ntnu_blind_test_1" (the NTNU model turbine of the Blind test 1 workshop).
    pub preset: String,
    /// Also give the zone's cylinder the published rotor's radius (false: the blade is scaled
    /// to the zone's radius, its table being in r/R and chord/R).
    #[serde(default)]
    pub full_size: bool,
}

fn blade_preset(s: &mut Session, p: BladePreset) -> Result<Output, ApiError> {
    let Some(rotor) = preset(&p.preset) else {
        let ids: Vec<&str> = presets().iter().map(|r| r.id).collect();
        return Err(bad(format!("no published rotor \"{}\": choose one of {}", p.preset, ids.join(", "))));
    };
    let region = s.case.setup.regions.by_name(&p.region).ok_or_else(|| bad(format!("no region named \"{}\"", p.region)))?;
    let mut z = region.zones.by_name(&p.zone).cloned().ok_or_else(|| bad(format!("region \"{}\" has no zone \"{}\"", p.region, p.zone)))?;
    let ZoneShape::Cylinder { radius, .. } = &mut z.shape else {
        return Err(bad(format!("zone \"{}\" is not a cylinder: a rotor's zone is a cylinder whose radius is the tip's", p.zone)));
    };
    if p.full_size {
        *radius = rotor.radius;
    }
    let hub = rotor.hub_ratio * *radius;
    let blades = (rotor.blades)();
    match &mut z.model {
        ZoneModel::ActuatorDisk(d) => {
            d.mode = DiskMode::BladeElement;
            d.blades = Some(blades.clone());
            d.hub_radius = hub;
            if let Some(r) = rotor.rotation {
                d.rotation = r;
            }
        }
        ZoneModel::ActuatorLine(l) => {
            l.blades = blades.clone();
            l.hub_radius = hub;
            if let Some(r) = rotor.rotation {
                l.rotation = r;
            }
        }
        other => return Err(bad(format!("zone \"{}\" is {}, not a rotor: make it a propeller disk or an actuator line first", p.zone, other.label().to_lowercase()))),
    }
    let d = s.case.setup.apply(SetupEdit::SetZone { region: p.region.clone(), zone: z }).map_err(bad)?;
    s.case.sync_solver_from_physics();
    s.push_criteria();
    let missing: Vec<String> = blades.polars.iter().filter(|x| x.rows.is_empty()).map(|x| format!("{}: {}", x.name, x.source)).collect();
    Ok(json!({
        "node": d.node,
        "changes": d.changes,
        "preset": rotor.label,
        "source": rotor.source,
        "polars_to_type": missing,
        "issues": s.case.issues().iter().filter(|i| i.node.0 == d.node.0).map(|i| i.message.clone()).collect::<Vec<_>>(),
    })
    .into())
}
