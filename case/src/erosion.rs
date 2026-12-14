// SPDX-License-Identifier: AGPL-3.0-or-later
//! Erosion of walls by particle impacts (STAR-CCM+: "Erosion" of a Lagrangian phase's wall
//! interaction; Fluent: "Erosion/Accretion" of the discrete phase model).
//!
//! Every time a parcel hits a wall the impact speed U, the angle α between the particle's path
//! and the wall, and the mass (or mass flow) the parcel carries are recorded. The *erosion
//! ratio* E (kg of wall per kg of particles) of the chosen law gives the mass the wall loses,
//! summed per wall face into an erosion rate, kg/(m² s), and, with the wall's density, a wall
//! thinning rate in mm per year. Particles keep bouncing (or stick) as the boundary says.
//!
//! * [`ErosionLaw::Dnv`] – DNV-RP-O501 (DNV 2011, "Managing sand production and erosion",
//!   Recommended Practice DNV-RP-O501, Section 7): E = K U^n F(α), with K and n of the wall
//!   material (Table 7-2) and the angle function F(α) of steel (Eq. 7.3, constants of Table 7-1).
//! * [`ErosionLaw::Oka`] – Oka, Okamura and Yoshida (2005), "Practical estimation of erosion
//!   damage caused by solid particle impact. Part 1: Effects of impact parameters on a
//!   predictive equation", Wear 259, 95–101, and Oka and Yoshida (2005), "Part 2: Mechanical
//!   properties of materials directly associated with erosion damage", Wear 259, 102–109:
//!   E(α) = E90 · sin(α)^n1 · (1 + Hv (1 − sin α))^n2 from the wall's Vickers hardness Hv.
//! * [`ErosionLaw::Finnie`] – Finnie (1960), "Erosion of surfaces by solid particles", Wear 3,
//!   87–103: ideal cutting of a ductile wall by sharp particles, strongest at shallow angles
//!   and zero at normal impact.
//!
//! Units are SI: speeds in m/s, densities in kg/m³, hardness in GPa (as the papers give it).

use crate::issue::{Issue, NodePath};
use serde::{Deserialize, Serialize};
use serde_json::json;

fn is_false(b: &bool) -> bool {
    !*b
}

fn is_zero(x: &f64) -> bool {
    *x == 0.0
}

/// Seconds in a year (365.25 days), for wall thinning in mm per year.
pub const SECONDS_PER_YEAR: f64 = 3.155_76e7;

/// Which formula gives the mass a wall loses per mass of particles hitting it.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum ErosionLaw {
    /// DNV-RP-O501 (2011), Section 7: E = K U^n F(α), the generic model for sand in steel, titanium
    /// and GRP pipes (Fluent: "DNV" erosion model).
    #[default]
    Dnv,
    /// Oka, Okamura and Yoshida (2005): erosion at normal impact from the wall's hardness, the
    /// particle speed and size, times an angle function that also depends on the hardness
    /// (Fluent: "Oka" erosion model).
    Oka,
    /// Finnie (1960): ideal cutting of ductile walls by sharp particles. Gives no erosion at
    /// normal impact, so it underestimates erosion where particles hit head on.
    Finnie,
}

impl ErosionLaw {
    pub fn label(self) -> &'static str {
        match self {
            ErosionLaw::Dnv => "DNV-RP-O501",
            ErosionLaw::Oka => "Oka",
            ErosionLaw::Finnie => "Finnie",
        }
    }

    /// Does the law need the wall's hardness?
    pub fn needs_hardness(self) -> bool {
        matches!(self, ErosionLaw::Oka | ErosionLaw::Finnie)
    }
}

/// The wall material, for erosion: its density (for the thinning rate), the DNV constants K and
/// n, and its Vickers hardness (Oka; Finnie's flow stress).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct WallMaterial {
    /// A preset's name, or the user's own.
    pub name: String,
    /// kg/m³.
    pub density: f64,
    /// DNV K, kg of wall per kg of particles at 1 m/s, (m/s)^-n.
    pub k: f64,
    /// DNV velocity exponent n.
    pub n: f64,
    /// Vickers hardness, GPa (Oka; Finnie takes it as the flow stress); 0 = not known.
    #[serde(default, skip_serializing_if = "is_zero")]
    pub hardness: f64,
}

/// The wall material presets: key, label and where the values come from.
pub const MATERIALS: [(&str, &str, &str); 5] = [
    ("steel", "Steel", "DNV-RP-O501 (2011) Table 7-2, steel grades"),
    ("stainless_steel_316", "Stainless steel 316", "density and Vickers hardness 1.83 GPa as used with Oka's model for sand on 316 stainless steel (ASME FEDSM-ICNMM2010-31271, Section 2.3); K and n of DNV-RP-O501 (2011) Table 7-2, steel grades"),
    ("titanium", "Titanium", "DNV-RP-O501 (2011) Table 7-2, titanium grades"),
    ("grp_epoxy", "GRP (epoxy)", "DNV-RP-O501 (2011) Table 7-2, GRP/epoxy; with the angle function DNV states for steel (Table 7-1), though GRP, being brittle, erodes most head on"),
    ("grp_vinyl_ester", "GRP (vinyl ester)", "DNV-RP-O501 (2011) Table 7-2, GRP/vinyl ester; with the angle function DNV states for steel (Table 7-1), though GRP, being brittle, erodes most head on"),
];

impl WallMaterial {
    /// Steel (DNV-RP-O501 (2011) Table 7-2: K = 2.0e-9 (m/s)^-2.6, n = 2.6, 7800 kg/m³).
    pub fn steel() -> WallMaterial {
        WallMaterial { name: "Steel".into(), density: 7800.0, k: 2.0e-9, n: 2.6, hardness: 0.0 }
    }

    /// A preset by key ([`MATERIALS`]).
    pub fn preset(key: &str) -> Option<WallMaterial> {
        let m = |name: &str, density: f64, k: f64, n: f64, hardness: f64| WallMaterial { name: name.into(), density, k, n, hardness };
        Some(match key {
            "steel" => WallMaterial::steel(),
            "stainless_steel_316" => m("Stainless steel 316", 7990.0, 2.0e-9, 2.6, 1.83),
            "titanium" => m("Titanium", 4500.0, 2.0e-9, 2.6, 0.0),
            "grp_epoxy" => m("GRP (epoxy)", 1800.0, 0.3e-9, 3.6, 0.0),
            "grp_vinyl_ester" => m("GRP (vinyl ester)", 1800.0, 0.6e-9, 3.6, 0.0),
            _ => return None,
        })
    }

    /// The preset this material is (same name and values), if any: its key and source.
    pub fn source(&self) -> Option<(&'static str, &'static str)> {
        MATERIALS.iter().find(|(k, _, _)| WallMaterial::preset(k).as_ref() == Some(self)).map(|(k, _, s)| (*k, *s))
    }

    pub fn problem(&self, law: ErosionLaw) -> Option<String> {
        let pos = |x: f64| x.is_finite() && x > 0.0;
        if !pos(self.density) {
            return Some(format!("wall material {}: the density must be above zero, kg/m³ (steel 7800)", self.name));
        }
        if law == ErosionLaw::Dnv && (!pos(self.k) || !pos(self.n)) {
            return Some(format!("wall material {}: the DNV constants K and n must be above zero (steel: K = 2.0e-9, n = 2.6)", self.name));
        }
        if law.needs_hardness() && !pos(self.hardness) {
            return Some(format!(
                "the {} erosion law needs the wall's Vickers hardness: give wall material {} its hardness in GPa from its data sheet, or pick the preset Stainless steel 316",
                law.label(),
                self.name
            ));
        }
        if !(self.hardness.is_finite() && self.hardness >= 0.0) {
            return Some("the hardness is in GPa and must be zero (not known) or more".into());
        }
        None
    }
}

/// How the particle bounces off an eroding wall.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum Restitution {
    /// The boundary's own rebound coefficients (`boundary.particles`).
    #[default]
    Boundary,
    /// Grant and Tabakoff (1975): normal and tangential restitution as polynomials of the impact
    /// angle, measured for sand on 2024 aluminium (Fluent's usual choice for erosion).
    GrantTabakoff,
}

/// One boundary's own erosion settings, overriding the physics' (STAR-CCM+: per-boundary wall
/// interaction; Fluent: per-wall erosion model).
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct WallErosion {
    /// The boundary's name (the command fills it in).
    #[serde(default)]
    pub boundary: String,
    /// No erosion on this boundary.
    #[serde(default, skip_serializing_if = "is_false")]
    pub off: bool,
    /// Its own erosion law (None: the physics').
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub law: Option<ErosionLaw>,
    /// Its own wall material (None: the physics').
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub material: Option<WallMaterial>,
}

/// Erosion of the walls the particles hit, part of a physics' particle model.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct Erosion {
    /// The erosion law of every wall (DNV-RP-O501 by default).
    #[serde(default)]
    pub law: ErosionLaw,
    /// The wall material of every wall (steel by default).
    #[serde(default = "WallMaterial::steel")]
    pub material: WallMaterial,
    /// How particles bounce off eroding walls (the boundary's coefficients by default).
    #[serde(default)]
    pub restitution: Restitution,
    /// Oka's constant K of the particles, mm³ of wall per kg of particles: 0 = automatic (65,
    /// silica sand; Oka and Yoshida 2005).
    #[serde(default, skip_serializing_if = "is_zero")]
    pub oka_k: f64,
    /// Finnie: the share of the particles that cut the wall ideally, 0 = automatic (0.5, Finnie
    /// 1960).
    #[serde(default, skip_serializing_if = "is_zero")]
    pub finnie_share: f64,
    /// Boundaries with their own settings, or none.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub walls: Vec<WallErosion>,
}

impl Default for Erosion {
    fn default() -> Self {
        Erosion { law: ErosionLaw::Dnv, material: WallMaterial::steel(), restitution: Restitution::Boundary, oka_k: 0.0, finnie_share: 0.0, walls: vec![] }
    }
}

impl Erosion {
    /// Oka's K for silica sand (Oka and Yoshida 2005).
    pub const OKA_K: f64 = 65.0;
    /// Finnie's share of ideally cutting particles (Finnie 1960: about half).
    pub const FINNIE_SHARE: f64 = 0.5;

    pub fn oka_constant(&self) -> f64 {
        if self.oka_k > 0.0 && self.oka_k.is_finite() {
            self.oka_k
        } else {
            Self::OKA_K
        }
    }

    pub fn finnie_constant(&self) -> f64 {
        if self.finnie_share > 0.0 && self.finnie_share.is_finite() {
            self.finnie_share.min(1.0)
        } else {
            Self::FINNIE_SHARE
        }
    }

    /// The law and material of boundary `name`, None when it does not erode.
    pub fn for_boundary(&self, name: &str) -> Option<(ErosionLaw, &WallMaterial)> {
        match self.walls.iter().find(|w| w.boundary == name) {
            Some(w) if w.off => None,
            Some(w) => Some((w.law.unwrap_or(self.law), w.material.as_ref().unwrap_or(&self.material))),
            None => Some((self.law, &self.material)),
        }
    }

    /// What is wrong with the settings, in plain words.
    pub fn problem(&self) -> Option<String> {
        if let Some(p) = self.material.problem(self.law) {
            return Some(p);
        }
        if self.oka_k < 0.0 || !self.oka_k.is_finite() || self.finnie_share < 0.0 || !self.finnie_share.is_finite() {
            return Some("Oka's K and Finnie's share must be zero (automatic) or above".into());
        }
        for w in &self.walls {
            if w.off {
                continue;
            }
            let law = w.law.unwrap_or(self.law);
            if let Some(p) = w.material.as_ref().unwrap_or(&self.material).problem(law) {
                return Some(format!("boundary {}: {p}", w.boundary));
            }
        }
        None
    }

    /// One line for reports: the law, material and restitution.
    pub fn describe(&self) -> String {
        let r = match self.restitution {
            Restitution::Boundary => "",
            Restitution::GrantTabakoff => ", Grant-Tabakoff rebound",
        };
        format!("erosion by {} on {}{r}", self.law.label(), self.material.name)
    }
}

/// `boundary.erosion`: give boundary `name` of region `region` its own erosion settings, or
/// (None) let it follow the physics' again. The region's physics must have erosion on.
pub fn set_boundary(setup: &mut crate::setup::Setup, region: &str, name: &str, erosion: Option<WallErosion>) -> Result<NodePath, String> {
    let r = setup.regions.iter().find(|r| r.name == region).ok_or_else(|| format!("no region {region}"))?;
    if !r.boundaries.iter().any(|b| b.name == name) {
        return Err(format!("region {region} has no boundary {name}"));
    }
    let physics = r.physics.clone();
    let c = setup.physics.0.iter_mut().find(|c| c.name == physics).ok_or_else(|| format!("no physics {physics}"))?;
    let Some(model) = c.particles.as_mut() else {
        return Err(format!("physics {physics} has no particle model: switch particles on (particles.set) and give it erosion first"));
    };
    let Some(e) = model.erosion.as_mut() else {
        return Err(format!("physics {physics} has erosion off: switch it on with particles.set (particles.erosion = {{}}) first"));
    };
    let mut next = e.clone();
    next.walls.retain(|w| w.boundary != name);
    if let Some(mut w) = erosion {
        w.boundary = name.into();
        next.walls.push(w);
    }
    if let Some(p) = next.problem() {
        return Err(p);
    }
    *e = next;
    c.provenance.touch();
    Ok(NodePath::new(&["regions", region, name]))
}

/// The fix for erosion settings that need a hardness the wall material lacks: the same particle
/// model with the wall made of stainless steel 316 (the preset with a hardness).
pub fn hardness_fix(physics: &str, model: &crate::particles::ParticleModel) -> Option<(&'static str, &'static str, serde_json::Value)> {
    let e = model.erosion.as_ref()?;
    if !(e.law.needs_hardness() && e.material.hardness <= 0.0) {
        return None;
    }
    let mut fixed = model.clone();
    fixed.erosion.as_mut()?.material = WallMaterial::preset("stainless_steel_316")?;
    Some(("Use stainless steel 316", "particles.set", json!({"physics": physics, "particles": fixed})))
}

/// Problems with the per-boundary erosion settings of `setup` (the settings themselves are
/// checked with the particle model, rule `particles.settings`).
pub fn issues(setup: &crate::setup::Setup) -> Vec<Issue> {
    let mut v = vec![];
    for c in setup.physics.iter() {
        let Some(e) = c.particles.as_ref().and_then(|m| m.erosion.as_ref()) else { continue };
        let node = NodePath::new(&["physics", &c.name, "particles"]);
        for r in setup.regions.iter().filter(|r| r.physics == c.name) {
            for w in &e.walls {
                let wall = r.boundaries.iter().find(|b| b.name == w.boundary).map(|b| matches!(b.kind, crate::setup::BoundaryKind::Wall { .. }));
                if wall != Some(true) {
                    let what = if wall.is_none() { "there is no such boundary" } else { "it is not a wall" };
                    v.push(
                        Issue::warning(node.clone(), format!("erosion settings are given for boundary {}, but {what}: they do nothing", w.boundary)).rule("boundary.erosion").fix(
                            "Remove them",
                            "boundary.erosion",
                            json!({"region": r.name, "name": w.boundary, "erosion": null}),
                        ),
                    );
                }
            }
        }
    }
    v
}

// ------------------------------------------------------------------ results

/// The erosion of one wall face that particles hit.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct FaceErosion {
    /// The face's index in the mesh.
    pub face: u32,
    /// Parcel impacts on it.
    pub impacts: u32,
    /// Erosion rate, kg/(m² s).
    pub rate: f64,
    /// Wall thinning rate, mm/year.
    pub thinning: f64,
}

/// The erosion of one wall boundary.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct BoundaryErosion {
    pub boundary: String,
    pub law: String,
    pub material: String,
    /// Parcel impacts, all faces together.
    pub impacts: u64,
    /// Mass the wall loses, kg/s.
    pub mass_rate: f64,
    /// Highest erosion rate of a face, kg/(m² s).
    pub max_rate: f64,
    /// Highest wall thinning rate of a face, mm/year.
    pub max_thinning: f64,
    /// Mean impact speed (weighted by the particle mass), m/s.
    pub mean_speed: f64,
    /// Mean impact angle from the wall (weighted by the particle mass), degrees.
    pub mean_angle: f64,
    /// The faces hit, with their impacts and rates.
    pub faces: Vec<FaceErosion>,
}

/// The erosion of a run: per wall boundary that particles hit.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct ErosionResults {
    /// The settings, in one line.
    pub method: String,
    pub boundaries: Vec<BoundaryErosion>,
    /// Smallest height of the cells next to the eroding walls (twice the distance of their centre
    /// from the wall), m: for the advisor's check against the particle size.
    #[serde(default)]
    pub min_wall_cell: f64,
}

impl ErosionResults {
    /// One line for a run note: "erosion: Bend 2.1e-9 kg/s, at most 0.31 mm/year (412 impacts)".
    pub fn summary(&self) -> String {
        if self.boundaries.is_empty() {
            return "erosion: no particle hit an eroding wall".into();
        }
        let parts: Vec<String> =
            self.boundaries.iter().map(|b| format!("{} {:.3e} kg/s, at most {:.3} mm/year ({} impacts)", b.boundary, b.mass_rate, b.max_thinning, b.impacts)).collect();
        format!("erosion: {}", parts.join("; "))
    }

    /// The fewest impacts on a hit face of any boundary, and the share of hit faces with fewer than
    /// `n` impacts (the advisor's check that the erosion map is statistically meaningful).
    pub fn sparse_faces(&self, n: u32) -> (u32, f64) {
        let faces: Vec<&FaceErosion> = self.boundaries.iter().flat_map(|b| &b.faces).collect();
        let fewest = faces.iter().map(|f| f.impacts).min().unwrap_or(0);
        let few = faces.iter().filter(|f| f.impacts < n).count() as f64 / faces.len().max(1) as f64;
        (fewest, few)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn presets_defaults_and_overrides() {
        let e: Erosion = serde_json::from_str("{}").unwrap();
        assert_eq!(e, Erosion::default());
        assert!(e.problem().is_none());
        assert_eq!(e.material.source().unwrap().0, "steel");
        for (k, _, _) in MATERIALS {
            assert!(WallMaterial::preset(k).unwrap().problem(ErosionLaw::Dnv).is_none(), "{k}");
        }
        // Oka needs the hardness: steel has none, 316 has it
        let oka = Erosion { law: ErosionLaw::Oka, ..Erosion::default() };
        assert!(oka.problem().unwrap().contains("hardness"));
        let ss = Erosion { material: WallMaterial::preset("stainless_steel_316").unwrap(), ..oka };
        assert!(ss.problem().is_none());
        // per-boundary overrides
        let mut e = Erosion::default();
        e.walls.push(WallErosion { boundary: "Outlet pipe".into(), off: true, ..Default::default() });
        e.walls.push(WallErosion { boundary: "Bend".into(), law: Some(ErosionLaw::Finnie), material: WallMaterial::preset("stainless_steel_316"), ..Default::default() });
        assert!(e.for_boundary("Outlet pipe").is_none());
        assert_eq!(e.for_boundary("Bend").unwrap().0, ErosionLaw::Finnie);
        assert_eq!(e.for_boundary("Wall").unwrap(), (ErosionLaw::Dnv, &WallMaterial::steel()));
        assert!(e.problem().is_none());
        e.walls[1].material = None;
        assert!(e.problem().unwrap().starts_with("boundary Bend"));
    }
}
