// SPDX-License-Identifier: AGPL-3.0-or-later
//! Ventilation and indoor climate in the run model: what a physics reports about how well a room
//! is ventilated and how comfortable the people in it are ("Mean age of air" and thermal comfort
//! field functions in STAR-CCM+, a user-defined scalar and custom field functions in Fluent,
//! "Age of air" and "Thermal comfort parameters" in SimScale).
//!
//! * **Local mean age of air** τ_p: the average time the air at a point has spent in the room
//!   since it came in (Sandberg 1981, *What is ventilation efficiency?*, Building and
//!   Environment 16(2), 123–135; Etheridge & Sandberg 1996, *Building Ventilation: Theory and
//!   Measurement*, Wiley). It is a transported scalar with a source of one second per second,
//!   zero where fresh air comes in:
//!
//!   ```text
//!   ∂τ/∂t + ∇·(u τ) = ∇·(D_eff ∇τ) + 1
//!   ```
//!
//!   In a steady flow the air leaving the room is on average exactly the **nominal time
//!   constant** τ_n = V/Q old (room volume over supply air flow; ACH = 3600/τ_n air changes per
//!   hour). From the age follow the **local air change index** τ_n/τ_p, the **air change
//!   effectiveness** τ_n/⟨τ⟩ (ASHRAE Standard 129-1997: the age that full mixing would give
//!   over the mean age where people breathe; 1 for full mixing, above 1 when fresh air reaches
//!   the occupants first) and the **air exchange efficiency** τ_n/(2⟨τ⟩) of the room (Sandberg
//!   1981: 50 % for full mixing, 100 % for piston flow).
//! * **Contaminant removal effectiveness** of a gas of the mixture (usually one a release zone
//!   gives off): (c_e − c_s)/(⟨c⟩ − c_s) with the concentrations at the exhaust, the supply and
//!   the mean in the occupied zone (Sandberg 1981; 1 for full mixing).
//! * **Thermal comfort** ([`crate::comfort`]): PMV and PPD (ISO 7730:2005, Fanger 1970), the
//!   draught rate (Fanger et al. 1988), the mean radiant and operative temperatures, for the
//!   activity and clothing of the occupants.
//! * **Humidity**: relative humidity and dew point from the water vapour of the mixture, or from
//!   one relative humidity of the room air; the **condensation risk** of walls colder than the
//!   dew point of the air next to them.
//!
//! Averages and worst values are taken over the **occupied zone**: the whole region, a box, or
//! the usual zone of a room (from the floor to 1.8 m, away from the walls; ASHRAE Standard 55).

use crate::issue::{Issue, NodePath};
use crate::setup::{BoundaryKind, Continuum, Setup};
use crate::units::{point, In};
use serde::{Deserialize, Serialize};
use serde_json::json;

fn yes() -> bool {
    true
}

/// The ventilation and indoor-climate results of a physics. Parts that are off are written as
/// null, so a whole object sent to `ventilation.set` or `comfort.set` (which keep what a partial
/// one leaves out) switches them off.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct Ventilation {
    /// Solve the local mean age of air (on by default): a transported scalar, zero at the
    /// inlets and growing one second per second in the room.
    #[serde(default = "yes")]
    pub age_of_air: bool,
    /// A gas of the mixture whose removal is reported (contaminant removal effectiveness and
    /// local air quality index): usually the gas a release zone gives off, such as CO2 from
    /// people. None: no contaminant.
    #[serde(default)]
    pub contaminant: Option<String>,
    /// Thermal comfort of the occupants: PMV, PPD, draught rate, mean radiant and operative
    /// temperature. Needs heat (the energy equation). None: not worked out.
    #[serde(default)]
    pub comfort: Option<Comfort>,
    /// Relative humidity of the room air at its starting temperature, %, where the air carries
    /// no water vapour of its own (50 %: the middle of the 30 to 70 % usually designed for).
    /// With water vapour in the mixture the vapour itself sets the humidity.
    #[serde(default = "Ventilation::default_relative_humidity")]
    pub relative_humidity: f64,
    /// Where people are: averages and worst values of age and comfort are taken over it.
    #[serde(default)]
    pub occupied_zone: OccupiedZone,
}

impl Default for Ventilation {
    fn default() -> Self {
        Ventilation {
            age_of_air: true,
            contaminant: None,
            comfort: None,
            relative_humidity: Ventilation::RELATIVE_HUMIDITY,
            occupied_zone: OccupiedZone::WholeRegion,
        }
    }
}

impl Ventilation {
    /// The relative humidity taken where the air carries no water vapour, %.
    pub const RELATIVE_HUMIDITY: f64 = 50.0;

    fn default_relative_humidity() -> f64 {
        Ventilation::RELATIVE_HUMIDITY
    }

    /// Age of air and comfort with the usual office settings.
    pub fn with_comfort() -> Ventilation {
        Ventilation {
            comfort: Some(Comfort::default()),
            ..Ventilation::default()
        }
    }

    /// What is wrong with the settings, if anything.
    pub fn problem(&self) -> Option<String> {
        if !(self.relative_humidity.is_finite() && (0.0..=100.0).contains(&self.relative_humidity))
        {
            return Some("the relative humidity must be between 0 and 100 %".into());
        }
        if self
            .contaminant
            .as_ref()
            .is_some_and(|c| c.trim().is_empty())
        {
            return Some(
                "name the contaminant gas (one of the mixture's gases), or leave it out".into(),
            );
        }
        if let Some(p) = self.comfort.as_ref().and_then(|c| c.problem()) {
            return Some(p);
        }
        self.occupied_zone
            .problem()
            .map(|p| format!("occupied zone: {p}"))
    }
}

/// The occupants and how their mean radiant temperature is found, for PMV, PPD and the draught
/// rate (ISO 7730:2005).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct Comfort {
    /// Metabolic rate of the occupants, met (1 met = 58.2 W/m² of skin; 1.2: seated office
    /// work, see [`ACTIVITIES`]).
    #[serde(default = "Comfort::default_metabolic_rate")]
    pub metabolic_rate: f64,
    /// Clothing insulation, clo (1 clo = 0.155 m²·K/W; 0.5 summer, 1.0 winter indoor clothing,
    /// see [`CLOTHING`]).
    #[serde(default = "Comfort::default_clothing")]
    pub clothing: f64,
    /// Effective mechanical power, met (0 for almost all activities).
    #[serde(default)]
    pub external_work: f64,
    /// Where the mean radiant temperature comes from.
    #[serde(default)]
    pub radiant_temperature: RadiantTemperature,
    /// Turbulence intensity for the draught rate, % (None: from the turbulence model's k where
    /// the run has one, else 40 %, ISO 7730's value for when it is not known).
    #[serde(default)]
    pub turbulence_intensity: Option<f64>,
}

impl Default for Comfort {
    fn default() -> Self {
        Comfort {
            metabolic_rate: Comfort::METABOLIC_RATE,
            clothing: Comfort::CLOTHING,
            external_work: 0.0,
            radiant_temperature: RadiantTemperature::Automatic,
            turbulence_intensity: None,
        }
    }
}

impl Comfort {
    /// Seated office work, met (ISO 7730:2005 Table B.1: sedentary activity).
    pub const METABOLIC_RATE: f64 = 1.2;
    /// Winter indoor clothing, clo (ASHRAE Standard 55: typical winter clothing 1.0 clo).
    pub const CLOTHING: f64 = 1.0;

    fn default_metabolic_rate() -> f64 {
        Comfort::METABOLIC_RATE
    }

    fn default_clothing() -> f64 {
        Comfort::CLOTHING
    }

    /// What is wrong with the settings, if anything.
    pub fn problem(&self) -> Option<String> {
        if !(self.metabolic_rate.is_finite() && self.metabolic_rate > 0.0) {
            return Some(
                "the metabolic rate must be above zero (1.2 met for seated office work)".into(),
            );
        }
        if !(self.clothing.is_finite() && self.clothing >= 0.0) {
            return Some("the clothing insulation must be zero or more (0.5 clo summer, 1.0 clo winter clothing)".into());
        }
        if !(self.external_work.is_finite()
            && self.external_work >= 0.0
            && self.external_work < self.metabolic_rate)
        {
            return Some("the mechanical power must be zero or more and below the metabolic rate (0 for almost all activities)".into());
        }
        if self
            .turbulence_intensity
            .is_some_and(|t| !(t.is_finite() && (0.0..=100.0).contains(&t)))
        {
            return Some("the turbulence intensity must be between 0 and 100 %".into());
        }
        if let RadiantTemperature::Fixed { value } = self.radiant_temperature {
            if !(value.is_finite() && value > 0.0) {
                return Some("the mean radiant temperature is in kelvin and must be above zero (20 °C is 293.15 K)".into());
            }
        }
        None
    }

    /// The preset activity with this metabolic rate, if any.
    pub fn activity(&self) -> Option<&'static Activity> {
        ACTIVITIES
            .iter()
            .find(|a| (a.met - self.metabolic_rate).abs() < 1e-9)
    }

    /// The preset clothing with this insulation, if any.
    pub fn clothing_preset(&self) -> Option<&'static Clothing> {
        CLOTHING
            .iter()
            .find(|c| (c.clo - self.clothing).abs() < 1e-9)
    }

    /// "1.2 met, 1.0 clo".
    pub fn label(&self) -> String {
        format!("{} met, {} clo", self.metabolic_rate, self.clothing)
    }
}

/// Where the mean radiant temperature of the occupants comes from.
#[derive(Clone, Copy, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(tag = "type", rename_all = "snake_case")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum RadiantTemperature {
    /// From the surfaces round each point: with radiation on, the radiation model's incident
    /// radiation (discrete ordinates, P-1) or the walls' radiosity (surface-to-surface); without
    /// it, the temperatures of the walls and openings, each weighted by the solid angle it fills
    /// as seen from the point (black surfaces, ISO 7726).
    #[default]
    Automatic,
    /// The air temperature: the walls are taken to be as warm as the air.
    AirTemperature,
    /// One value everywhere, K.
    Fixed { value: f64 },
}

impl RadiantTemperature {
    pub fn label(&self) -> String {
        match self {
            RadiantTemperature::Automatic => "from the surfaces round each point".into(),
            RadiantTemperature::AirTemperature => "the air temperature".into(),
            RadiantTemperature::Fixed { value } => format!("{:.1} everywhere", In(value - 273.15, "°C")),
        }
    }
}

/// The part of the room where people are.
#[derive(Clone, Copy, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(tag = "type", rename_all = "snake_case")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum OccupiedZone {
    /// The whole region.
    #[default]
    WholeRegion,
    /// The usual occupied zone of a room: from the floor (the region's lowest point along
    /// gravity) up to `height` (m), and `clearance` (m) in from the sides of the region's
    /// bounding box (sides closer together than twice that, such as the faces of a 2D slice,
    /// are not trimmed). ASHRAE Standard 55 takes 1.8 m, 1.0 m from outside walls and windows
    /// and 0.3 m from inside walls; EN 16798-1 and EN 13779 tabulate their own distances.
    Room { height: f64, clearance: f64 },
    /// A box with sides along x, y and z, from corner `min` to corner `max` (m).
    Box { min: [f64; 3], max: [f64; 3] },
}

impl OccupiedZone {
    /// The top of the occupied zone of standing people, m (ASHRAE Standard 55).
    pub const HEIGHT: f64 = 1.8;
    /// The top of the occupied zone of seated people, m (ASHRAE Standard 55 measures them at
    /// 0.1, 0.6 and 1.1 m).
    pub const SEATED_HEIGHT: f64 = 1.1;
    /// Distance from the walls, m: between ASHRAE Standard 55's 1.0 m from outside walls and
    /// windows and 0.3 m from inside walls.
    pub const CLEARANCE: f64 = 0.5;

    /// The usual occupied zone of a room with standing people.
    pub fn room() -> OccupiedZone {
        OccupiedZone::Room {
            height: OccupiedZone::HEIGHT,
            clearance: OccupiedZone::CLEARANCE,
        }
    }

    /// What is wrong with the zone, if anything.
    pub fn problem(&self) -> Option<String> {
        match *self {
            OccupiedZone::WholeRegion => None,
            OccupiedZone::Room { height, clearance } => {
                if !(height.is_finite() && height > 0.0) {
                    Some("the height must be above 0 m (1.8 m standing, 1.1 m seated)".into())
                } else if !(clearance.is_finite() && clearance >= 0.0) {
                    Some("the distance from the walls must be 0 m or more".into())
                } else {
                    None
                }
            }
            OccupiedZone::Box { min, max } => {
                let finite = min.iter().chain(&max).all(|x| x.is_finite());
                (!(finite && (0..3).all(|a| max[a] > min[a]))).then(|| {
                    "each side of the box must run from a smaller to a larger value".into()
                })
            }
        }
    }

    /// "the whole region", "up to 1.8 m, 0.5 m from the walls", "the box (0, 0, 0) m to (3, 1.8, 1) m".
    pub fn label(&self) -> String {
        let p = |v: [f64; 3]| point(v, "m", |x| x.to_string());
        match self {
            OccupiedZone::WholeRegion => "the whole region".into(),
            OccupiedZone::Room { height, clearance } => {
                format!("up to {} above the floor, {} from the walls", In(*height, "m"), In(*clearance, "m"))
            }
            OccupiedZone::Box { min, max } => format!("the box {} to {}", p(*min), p(*max)),
        }
    }
}

/// A preset activity, with its metabolic rate (ISO 7730:2005 Table B.1).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Activity {
    pub id: &'static str,
    pub label: &'static str,
    /// Metabolic rate, met.
    pub met: f64,
}

/// Activities and their metabolic rates, ISO 7730:2005 Table B.1 (1 met = 58.2 W/m²).
pub const ACTIVITIES: [Activity; 5] = [
    Activity {
        id: "reclining",
        label: "Reclining",
        met: 0.8,
    },
    Activity {
        id: "seated_relaxed",
        label: "Seated, relaxed",
        met: 1.0,
    },
    Activity {
        id: "office",
        label: "Seated office work, school, home",
        met: 1.2,
    },
    Activity {
        id: "standing_light",
        label: "Standing, light activity (shopping, laboratory)",
        met: 1.6,
    },
    Activity {
        id: "standing_medium",
        label: "Standing, medium activity (shop assistant, housework, machine work)",
        met: 2.0,
    },
];

/// A preset clothing ensemble, with its insulation.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Clothing {
    pub id: &'static str,
    pub label: &'static str,
    /// Insulation, clo.
    pub clo: f64,
}

/// The typical indoor clothing of ASHRAE Standard 55's comfort zone (and of its PMV examples):
/// 0.5 clo in summer, 1.0 clo in winter.
pub const CLOTHING: [Clothing; 2] = [
    Clothing {
        id: "summer",
        label: "Summer: trousers and a short-sleeved shirt",
        clo: 0.5,
    },
    Clothing {
        id: "winter",
        label: "Winter: trousers, a long-sleeved shirt and a sweater or jacket",
        clo: 1.0,
    },
];

/// The physics called `name`, to change.
fn physics_mut<'a>(s: &'a mut Setup, name: &str) -> Result<&'a mut Continuum, String> {
    let i = s
        .physics
        .find(name)
        .ok_or_else(|| format!("no physics named \"{name}\""))?;
    Ok(s.physics.get_mut(i).unwrap())
}

fn node(physics: &str) -> NodePath {
    NodePath::new(&["physics", physics, "ventilation"])
}

/// `ventilation.set`: switch the results on with `v`, or off (None).
pub fn set(s: &mut Setup, physics: &str, v: Option<Ventilation>) -> Result<NodePath, String> {
    if let Some(p) = v.as_ref().and_then(|v| v.problem()) {
        return Err(p);
    }
    let c = physics_mut(s, physics)?;
    c.ventilation = v;
    c.provenance.touch();
    Ok(node(physics))
}

/// `comfort.set`: the comfort settings (None: no comfort results); switches the ventilation
/// results on when they are off.
pub fn set_comfort(
    s: &mut Setup,
    physics: &str,
    comfort: Option<Comfort>,
) -> Result<NodePath, String> {
    if let Some(p) = comfort.as_ref().and_then(|c| c.problem()) {
        return Err(p);
    }
    let c = physics_mut(s, physics)?;
    match (c.ventilation.as_mut(), comfort) {
        (Some(v), comfort) => v.comfort = comfort,
        (None, Some(comfort)) => {
            c.ventilation = Some(Ventilation {
                comfort: Some(comfort),
                ..Ventilation::default()
            })
        }
        (None, None) => {}
    }
    c.provenance.touch();
    Ok(node(physics).child("comfort"))
}

/// `occupied_zone.set`: where the occupants are; switches the ventilation results on when they
/// are off.
pub fn set_occupied_zone(
    s: &mut Setup,
    physics: &str,
    zone: OccupiedZone,
) -> Result<NodePath, String> {
    if let Some(p) = zone.problem() {
        return Err(format!("occupied zone: {p}"));
    }
    let c = physics_mut(s, physics)?;
    c.ventilation
        .get_or_insert_with(Ventilation::default)
        .occupied_zone = zone;
    c.provenance.touch();
    Ok(node(physics).child("occupied_zone"))
}

/// The case check's findings on the ventilation results of every physics.
pub fn issues(s: &Setup) -> Vec<Issue> {
    let mut v = Vec::new();
    for c in s.physics.iter() {
        let Some(vent) = &c.ventilation else { continue };
        let n = node(&c.name);
        let off = json!({"physics": c.name, "ventilation": null});
        if let Some(p) = vent.problem() {
            v.push(Issue::error(n.clone(), p).rule("ventilation.settings"));
        }
        if c.free_surface() {
            v.push(
                Issue::error(
                    n.clone(),
                    "ventilation and comfort results are for one fluid: a free surface has none",
                )
                .rule("ventilation.free_surface")
                .fix("Switch them off", "ventilation.set", off.clone()),
            );
            continue;
        }
        if !c.equation_of_state.is_constant_density() {
            v.push(
                Issue::warning(n.clone(), "the density-based solver does not compute ventilation and comfort results: this run leaves them out")
                    .rule("ventilation.density_based")
                    .fix("Switch them off", "ventilation.set", off.clone()),
            );
        }
        // where the air comes in
        let regions: Vec<_> = s.regions.iter().filter(|r| r.physics == c.name).collect();
        let open = regions.iter().any(|r| {
            r.boundaries.iter().any(|b| {
                matches!(
                    b.kind,
                    BoundaryKind::Inlet { .. } | BoundaryKind::Outlet { .. }
                )
            })
        });
        if vent.age_of_air && !regions.is_empty() && !open {
            v.push(Issue::warning(n.clone(), "the age of air counts from where fresh air comes in, and the regions of this physics have no inlet or outlet").rule("ventilation.no_supply"));
        }
        // the gas whose removal is reported
        let releases: Vec<String> = c
            .species
            .iter()
            .flat_map(|sp| sp.releases.iter().map(|r| r.gas.clone()))
            .collect();
        let without = Ventilation {
            contaminant: None,
            ..vent.clone()
        };
        let without = json!({"physics": c.name, "ventilation": without});
        match (&vent.contaminant, &c.species) {
            (Some(g), None) => v.push(
                Issue::error(n.clone(), format!("the contaminant {g} must be a gas of the mixture, and this physics has none: add it (species.add)"))
                    .rule("ventilation.contaminant")
                    .fix("Leave the contaminant out", "ventilation.set", without.clone()),
            ),
            (Some(g), Some(sp)) if sp.component(g).is_none() => v.push(
                Issue::error(n.clone(), format!("the contaminant {g} is not a gas of the mixture ({})", sp.components.iter().map(|c| c.label()).collect::<Vec<_>>().join(", ")))
                    .rule("ventilation.contaminant")
                    .fix("Leave the contaminant out", "ventilation.set", without.clone()),
            ),
            (None, Some(_)) if !releases.is_empty() => {
                let with = Ventilation { contaminant: Some(releases[0].clone()), ..vent.clone() };
                v.push(
                    Issue::info(n.clone(), format!("{} is released in the room: report how well the ventilation removes it (contaminant removal effectiveness)", releases[0]))
                        .rule("ventilation.contaminant_unused")
                        .fix(format!("Report {}", releases[0]), "ventilation.set", json!({"physics": c.name, "ventilation": with})),
                )
            }
            _ => {}
        }
        // comfort and humidity need the temperature
        let heat = json!({"physics": c.name, "energy": {"initial_temperature": 293.15, "buoyancy": c.gravity.is_some()}});
        if vent.comfort.is_some() && c.energy.is_none() {
            v.push(
                Issue::error(n.child("comfort"), "thermal comfort needs the air temperature: switch heat on (the energy equation)")
                    .rule("comfort.needs_heat")
                    .fix("Switch heat on at 20 °C", "energy.set", heat.clone()),
            );
        } else if c.energy.is_none() {
            v.push(Issue::info(n.clone(), "without heat there is no relative humidity, dew point or condensation risk: those need the temperature").rule("ventilation.no_heat"));
        }
        if let OccupiedZone::Room { .. } = vent.occupied_zone {
            if c.gravity.is_none() {
                v.push(
                    Issue::error(n.child("occupied_zone"), "the occupied zone of a room starts at the floor, which gravity points to, and gravity is off")
                        .rule("ventilation.zone_gravity")
                        .fix("Use the whole region", "occupied_zone.set", json!({"physics": c.name, "zone": OccupiedZone::WholeRegion})),
                );
            }
        }
        if let Some(RadiantTemperature::Fixed { .. }) =
            vent.comfort.as_ref().map(|c| c.radiant_temperature)
        {
            if c.energy.as_ref().is_some_and(|e| e.radiation.is_some()) {
                v.push(Issue::info(n.child("comfort"), "the mean radiant temperature is fixed, so the radiation model's results do not reach the comfort results").rule("comfort.fixed_radiant"));
            }
        }
    }
    v
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn defaults_come_from_an_empty_object() {
        let v: Ventilation = serde_json::from_value(json!({})).unwrap();
        assert_eq!(v, Ventilation::default());
        assert!(v.age_of_air && v.comfort.is_none() && v.relative_humidity == 50.0);
        let c: Comfort = serde_json::from_value(json!({})).unwrap();
        assert_eq!(c, Comfort::default());
        assert_eq!(c.activity().unwrap().id, "office");
        assert_eq!(c.clothing_preset().unwrap().id, "winter");
        let z: OccupiedZone =
            serde_json::from_value(json!({"type": "room", "height": 1.1, "clearance": 0.3}))
                .unwrap();
        assert_eq!(
            z,
            OccupiedZone::Room {
                height: 1.1,
                clearance: 0.3
            }
        );
        // round trip, with the defaults left out where they are left out
        let v = Ventilation {
            comfort: Some(Comfort {
                radiant_temperature: RadiantTemperature::Fixed { value: 295.0 },
                ..Comfort::default()
            }),
            occupied_zone: OccupiedZone::room(),
            ..Ventilation::default()
        };
        let back: Ventilation = serde_json::from_value(serde_json::to_value(&v).unwrap()).unwrap();
        assert_eq!(back, v);
    }

    #[test]
    fn problems_are_found() {
        assert!(Ventilation::default().problem().is_none());
        assert!(Ventilation {
            relative_humidity: 120.0,
            ..Ventilation::default()
        }
        .problem()
        .is_some());
        assert!(Ventilation {
            contaminant: Some(" ".into()),
            ..Ventilation::default()
        }
        .problem()
        .is_some());
        let bad = |c: Comfort| {
            Ventilation {
                comfort: Some(c),
                ..Ventilation::default()
            }
            .problem()
        };
        assert!(bad(Comfort {
            metabolic_rate: 0.0,
            ..Comfort::default()
        })
        .is_some());
        assert!(bad(Comfort {
            clothing: -0.1,
            ..Comfort::default()
        })
        .is_some());
        assert!(bad(Comfort {
            external_work: 1.5,
            ..Comfort::default()
        })
        .is_some());
        assert!(bad(Comfort {
            turbulence_intensity: Some(140.0),
            ..Comfort::default()
        })
        .is_some());
        assert!(bad(Comfort {
            radiant_temperature: RadiantTemperature::Fixed { value: -3.0 },
            ..Comfort::default()
        })
        .is_some());
        assert!(OccupiedZone::Room {
            height: 0.0,
            clearance: 0.5
        }
        .problem()
        .is_some());
        assert!(OccupiedZone::Box {
            min: [0.0; 3],
            max: [1.0, 0.0, 1.0]
        }
        .problem()
        .is_some());
        assert!(OccupiedZone::room().problem().is_none());
    }

    /// A room with a supply, an exhaust and heat, without ventilation results.
    fn room() -> Setup {
        serde_json::from_value(json!({
            "physics": [{"name": "Air", "phases": {"type": "single", "material": "Air"}, "time": "steady",
                         "turbulence": "k_omega_sst", "gravity": [0.0, -9.81, 0.0],
                         "initial": {"type": "uniform", "velocity": [0.0, 0.0, 0.0]}}],
            "regions": [{"name": "Room", "physics": "Air",
                         "domain": {"upstream": 1.0, "downstream": 1.0, "sides": 1.0, "above": 1.0, "below": 1.0},
                         "boundaries": [
                            {"name": "Supply", "surfaces": ["supply"], "type": "inlet", "speed": 0.5, "direction": [1.0, 0.0, 0.0]},
                            {"name": "Exhaust", "surfaces": ["exhaust"], "type": "outlet", "pressure": 0.0},
                            {"name": "Walls", "surfaces": ["walls"], "type": "wall"}]}]
        }))
        .unwrap()
    }

    fn edit(s: &mut Setup, v: serde_json::Value) -> Result<(), String> {
        let e: crate::setup::SetupEdit = serde_json::from_value(v).map_err(|e| e.to_string())?;
        s.apply(e).map(|_| ())
    }

    fn rules(s: &Setup) -> Vec<String> {
        s.issues().into_iter().map(|i| i.rule).collect()
    }

    #[test]
    fn commands_switch_the_results_on_and_off() {
        let mut s = room();
        assert!(rules(&s)
            .iter()
            .all(|r| !r.starts_with("ventilation") && !r.starts_with("comfort")));
        edit(
            &mut s,
            json!({"command": "ventilation.set", "physics": "Air", "ventilation": {}}),
        )
        .unwrap();
        let air = |s: &Setup| s.physics.by_name("Air").unwrap().ventilation.clone();
        assert_eq!(air(&s), Some(Ventilation::default()));
        // without heat: a note on humidity; comfort needs heat, with a fix that switches it on
        assert!(rules(&s).contains(&"ventilation.no_heat".to_string()));
        edit(&mut s, json!({"command": "comfort.set", "physics": "Air", "comfort": {"metabolic_rate": 1.0, "clothing": 0.5}})).unwrap();
        assert_eq!(
            air(&s)
                .unwrap()
                .comfort
                .unwrap()
                .clothing_preset()
                .unwrap()
                .id,
            "summer"
        );
        let issue = s
            .issues()
            .into_iter()
            .find(|i| i.rule == "comfort.needs_heat")
            .expect("comfort needs heat");
        let fix = issue.fix.expect("a fix");
        let mut cmd = fix.params.clone();
        cmd["command"] = json!(fix.command);
        edit(&mut s, cmd).unwrap();
        assert!(s
            .physics
            .by_name("Air")
            .unwrap()
            .energy
            .as_ref()
            .is_some_and(|e| e.buoyancy));
        assert!(!rules(&s)
            .iter()
            .any(|r| r == "comfort.needs_heat" || r == "ventilation.no_heat"));
        // the occupied zone; bad values are refused
        edit(&mut s, json!({"command": "occupied_zone.set", "physics": "Air", "zone": {"type": "room", "height": 1.1, "clearance": 0.3}})).unwrap();
        assert_eq!(
            air(&s).unwrap().occupied_zone,
            OccupiedZone::Room {
                height: 1.1,
                clearance: 0.3
            }
        );
        assert!(edit(&mut s, json!({"command": "occupied_zone.set", "physics": "Air", "zone": {"type": "box", "min": [0, 0, 0], "max": [1, 0, 1]}})).is_err());
        assert!(edit(
            &mut s,
            json!({"command": "comfort.set", "physics": "Air", "comfort": {"clothing": -1.0}})
        )
        .is_err());
        assert!(edit(
            &mut s,
            json!({"command": "ventilation.set", "physics": "Nope", "ventilation": {}})
        )
        .is_err());
        // a contaminant must be a gas of the mixture; a released gas is offered
        let v = Ventilation {
            contaminant: Some("CO2".into()),
            ..air(&s).unwrap()
        };
        edit(
            &mut s,
            json!({"command": "ventilation.set", "physics": "Air", "ventilation": v}),
        )
        .unwrap();
        assert!(rules(&s).contains(&"ventilation.contaminant".to_string()));
        edit(
            &mut s,
            json!({"command": "species.add", "physics": "Air", "component": {"gas": "CO2"}}),
        )
        .unwrap();
        assert!(!rules(&s).contains(&"ventilation.contaminant".to_string()));
        let v = Ventilation {
            contaminant: None,
            ..air(&s).unwrap()
        };
        edit(
            &mut s,
            json!({"command": "ventilation.set", "physics": "Air", "ventilation": v}),
        )
        .unwrap();
        edit(&mut s, json!({"command": "release.set", "physics": "Air", "release": {"name": "People", "gas": "CO2", "mass_flow": 1e-5, "shape": {"type": "box", "min": [1, 0, 0], "max": [2, 1.2, 0.1]}}})).unwrap();
        let issue = s
            .issues()
            .into_iter()
            .find(|i| i.rule == "ventilation.contaminant_unused")
            .expect("offered");
        let fix = issue.fix.unwrap();
        assert_eq!(fix.params["ventilation"]["contaminant"], json!("CO2"));
        // off again
        edit(
            &mut s,
            json!({"command": "ventilation.set", "physics": "Air", "ventilation": null}),
        )
        .unwrap();
        assert_eq!(air(&s), None);
        assert!(rules(&s)
            .iter()
            .all(|r| !r.starts_with("ventilation") && !r.starts_with("comfort")));
    }
}
