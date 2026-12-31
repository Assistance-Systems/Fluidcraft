// SPDX-License-Identifier: AGPL-3.0-or-later
//! Cavitation settings of a physics ("Cavitation" multiphase interaction in STAR-CCM+, the
//! cavitation mass-transfer mechanism in Fluent): the liquid of a two-phase physics boils
//! where its pressure falls below its vapour pressure and condenses where it rises above it
//! again. The physics' phases are the liquid and its vapour (the gas of the free-surface
//! phases, built-in "Water vapour").
//!
//! What a user has to get right:
//! * Pressures in the mass transfer are absolute. The reference pressure is the absolute
//!   pressure at gauge pressure zero: an outlet at 0 Pa holds it, and with gravity it holds at
//!   height 0 and the liquid's weight adds below.
//! * The cavitation number σ = (p_ref − p_v) / (½ ρ_l U²) of the reference speed says how far
//!   the flow is from boiling: a body cavitates where its pressure coefficient falls below
//!   −σ (C_p,min ≈ −0.75 on a hemispherical head form: Rouse & McNown 1948).
//! * Vapour pressures: water 2339 Pa at 20 °C (IAPWS saturation line, Wagner & Pruß 1993), sea
//!   water of 35 g/kg 1674 Pa at 15 °C (Nayar et al. 2016).
//!
//! The solver side is `fluidcraft_fv::vof::cavitation`; its documentation has the model
//! equations and their sources.

use crate::issue::{Issue, NodePath};
use crate::resolved::{Input, Resolved};
use crate::setup::{BoundaryKind, Continuum, Initial, Phases, Setup, WATER_VAPOUR};
use crate::units::In;
use serde::{Deserialize, Serialize};
use serde_json::json;

/// How fast the liquid turns into vapour and back ("cavitation model").
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case", tag = "type")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum CavitationModel {
    /// Schnerr & Sauer (2001): the vapour is a cloud of bubbles, `bubble_density` per m³ of
    /// liquid, that grow and collapse at the Rayleigh speed √(2/3 |p − p_v| / ρ_l). One
    /// constant; the usual first choice.
    SchnerrSauer {
        #[serde(default = "CavitationModel::default_bubble_density")]
        bubble_density: f64,
        /// Radius of the nuclei that pure liquid holds, m: where the liquid has no vapour yet
        /// they count as vapour, so it can start to boil.
        #[serde(default = "CavitationModel::default_bubble_radius")]
        nucleus_radius: f64,
    },
    /// Zwart, Gerber & Belamri (2004): bubbles of radius `bubble_radius` grow from nucleation
    /// sites filling `nucleation_fraction` of the liquid; `evaporation` and `condensation` are
    /// the rate factors F_vap and F_cond.
    Zwart {
        #[serde(default = "CavitationModel::default_nucleation_fraction")]
        nucleation_fraction: f64,
        #[serde(default = "CavitationModel::default_bubble_radius")]
        bubble_radius: f64,
        #[serde(default = "CavitationModel::default_zwart_evaporation")]
        evaporation: f64,
        #[serde(default = "CavitationModel::default_zwart_condensation")]
        condensation: f64,
    },
    /// Kunz et al. (2000), empirical: evaporation C_dest ρ_v α_l (p_v − p)/(½ ρ_l U² · L/U)
    /// (Merkle's), condensation C_prod ρ_v α_l² α_v / (L/U). Needs the reference speed and
    /// length; the constants are fitted per case.
    Kunz {
        #[serde(default = "CavitationModel::default_empirical_evaporation")]
        evaporation: f64,
        #[serde(default = "CavitationModel::default_empirical_condensation")]
        condensation: f64,
    },
    /// Merkle, Feng & Buelow (1998), empirical: as Kunz's evaporation, and condensation
    /// C_prod ρ_v α_v (p − p_v)/(½ ρ_l U² · L/U). Needs the reference speed and length.
    Merkle {
        #[serde(default = "CavitationModel::default_empirical_evaporation")]
        evaporation: f64,
        #[serde(default = "CavitationModel::default_empirical_condensation")]
        condensation: f64,
    },
}

impl Default for CavitationModel {
    fn default() -> Self {
        CavitationModel::SchnerrSauer { bubble_density: 1e13, nucleus_radius: 1e-6 }
    }
}

impl CavitationModel {
    /// Every model's id, in picker order.
    pub const IDS: [&'static str; 4] = ["schnerr_sauer", "zwart", "kunz", "merkle"];

    fn default_bubble_density() -> f64 {
        1e13
    }
    fn default_bubble_radius() -> f64 {
        1e-6
    }
    fn default_nucleation_fraction() -> f64 {
        5e-4
    }
    fn default_zwart_evaporation() -> f64 {
        50.0
    }
    fn default_zwart_condensation() -> f64 {
        0.01
    }
    fn default_empirical_evaporation() -> f64 {
        9e5
    }
    fn default_empirical_condensation() -> f64 {
        3e4
    }

    /// The model with its default constants: Schnerr–Sauer n₀ = 10¹³ per m³ of liquid with
    /// nuclei of 1 µm; Zwart–Gerber–Belamri with the authors' r_nuc = 5·10⁻⁴, R_B = 1 µm,
    /// F_vap = 50, F_cond = 0.01; Kunz and Merkle with C_dest = 9·10⁵, C_prod = 3·10⁴ (the
    /// values usually quoted from Kunz et al. 2000).
    pub fn from_id(id: &str) -> Option<CavitationModel> {
        let e = Self::default_empirical_evaporation();
        let c = Self::default_empirical_condensation();
        Some(match id {
            "schnerr_sauer" => CavitationModel::default(),
            "zwart" => CavitationModel::Zwart { nucleation_fraction: 5e-4, bubble_radius: 1e-6, evaporation: 50.0, condensation: 0.01 },
            "kunz" => CavitationModel::Kunz { evaporation: e, condensation: c },
            "merkle" => CavitationModel::Merkle { evaporation: e, condensation: c },
            _ => return None,
        })
    }

    pub fn id(&self) -> &'static str {
        match self {
            CavitationModel::SchnerrSauer { .. } => "schnerr_sauer",
            CavitationModel::Zwart { .. } => "zwart",
            CavitationModel::Kunz { .. } => "kunz",
            CavitationModel::Merkle { .. } => "merkle",
        }
    }

    /// The name to show.
    pub fn label(&self) -> &'static str {
        Self::label_of(self.id())
    }

    pub fn label_of(id: &str) -> &'static str {
        match id {
            "schnerr_sauer" => "Schnerr–Sauer",
            "zwart" => "Zwart–Gerber–Belamri",
            "kunz" => "Kunz (empirical)",
            "merkle" => "Merkle (empirical)",
            _ => "unknown",
        }
    }

    /// The empirical models' rates scale with the time L/U of the reference length and speed.
    pub fn needs_time_scale(&self) -> bool {
        matches!(self, CavitationModel::Kunz { .. } | CavitationModel::Merkle { .. })
    }

    /// What is wrong with the constants, if anything.
    pub fn problem(&self) -> Option<String> {
        let ok = |x: f64| x.is_finite() && x > 0.0;
        let good = match *self {
            CavitationModel::SchnerrSauer { bubble_density, nucleus_radius } => ok(bubble_density) && ok(nucleus_radius),
            CavitationModel::Zwart { nucleation_fraction, bubble_radius, evaporation, condensation } => {
                ok(nucleation_fraction) && nucleation_fraction < 1.0 && ok(bubble_radius) && ok(evaporation) && ok(condensation)
            }
            CavitationModel::Kunz { evaporation, condensation } | CavitationModel::Merkle { evaporation, condensation } => ok(evaporation) && ok(condensation),
        };
        (!good).then(|| "the cavitation model's constants must be numbers above zero, and the nucleation fraction below one".to_string())
    }
}

/// Cavitation of a physics. See the module documentation.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct Cavitation {
    #[serde(default)]
    pub model: CavitationModel,
    /// Vapour pressure of the liquid, Pa (absolute) ("Saturation pressure", "Vaporization
    /// pressure"). Automatic: the liquid material's; 0 while it is not known.
    #[serde(default = "Cavitation::unknown_vapour_pressure")]
    pub vapour_pressure: Resolved<f64>,
    /// Absolute pressure at gauge pressure zero, Pa ("Reference pressure" in STAR-CCM+,
    /// "Operating pressure" in Fluent). Boundary pressures are gauge pressures on top of it.
    #[serde(default = "Cavitation::default_reference_pressure")]
    pub reference_pressure: f64,
    /// Speed of the cavitation number and of the empirical models' time scale, m/s.
    /// Automatic: the fastest inlet of the regions with this physics.
    #[serde(default = "Cavitation::unknown_speed")]
    pub reference_speed: Resolved<f64>,
    /// Length of the empirical models' time scale L/U, m: the chord of a foil, the diameter of
    /// a head form. Automatic: chosen by the solver from the mesh (the largest size of the
    /// parts' surfaces; 0 until then).
    #[serde(default = "Cavitation::unknown_length")]
    pub reference_length: Resolved<f64>,
}

impl Default for Cavitation {
    fn default() -> Self {
        Cavitation::new(CavitationModel::default())
    }
}

impl Cavitation {
    /// Standard sea-level atmosphere, Pa.
    pub const ATMOSPHERE: f64 = 101_325.0;

    pub fn new(model: CavitationModel) -> Cavitation {
        Cavitation {
            model,
            vapour_pressure: Self::unknown_vapour_pressure(),
            reference_pressure: Self::ATMOSPHERE,
            reference_speed: Self::unknown_speed(),
            reference_length: Self::unknown_length(),
        }
    }

    fn default_reference_pressure() -> f64 {
        Self::ATMOSPHERE
    }

    pub fn unknown_vapour_pressure() -> Resolved<f64> {
        Resolved::auto(0.0, "cavitation.vapour_pressure", "the liquid material's vapour pressure (not known yet)", vec![])
    }

    pub fn unknown_speed() -> Resolved<f64> {
        Resolved::auto(0.0, "cavitation.reference_speed", "the fastest inlet (there is none yet)", vec![])
    }

    pub fn unknown_length() -> Resolved<f64> {
        Resolved::auto(0.0, "cavitation.reference_length", "chosen by the solver from the mesh: the largest size of the parts' surfaces", vec![])
    }

    /// Bring the automatic values up to date: the vapour pressure of the liquid material
    /// `liquid` (name, vapour pressure if it has one) and the fastest inlet speed.
    pub fn refresh(&mut self, liquid: (&str, Option<f64>), fastest_inlet: Option<f64>) {
        let (name, pv) = liquid;
        let auto_pv = match pv {
            Some(p) => Resolved::auto(
                p,
                "cavitation.vapour_pressure",
                "the liquid material's vapour pressure",
                vec![Input::new("liquid", name).at(crate::issue::NodePath::new(&["materials", name]))],
            ),
            None => Resolved::auto(
                0.0,
                "cavitation.vapour_pressure",
                format!("the liquid material's vapour pressure: \"{name}\" has none, so it is not known"),
                vec![Input::new("liquid", name)],
            ),
        };
        self.vapour_pressure.refresh(auto_pv);
        let auto_u = match fastest_inlet.filter(|u| u.is_finite() && *u > 0.0) {
            Some(u) => Resolved::auto(u, "cavitation.reference_speed", "the fastest inlet of the regions with this physics", vec![Input::new("inlet speed", format!("{u} m/s"))]),
            None => Self::unknown_speed(),
        };
        self.reference_speed.refresh(auto_u);
        if !self.reference_length.locked && !self.reference_length.is_auto() {
            self.reference_length = Self::unknown_length();
        }
    }

    /// The cavitation number σ = (p_ref − p_v) / (½ ρ_l U²) at the reference pressure and
    /// speed, for a liquid of density `rho_l`; `None` while the speed or the vapour pressure is
    /// not known.
    pub fn cavitation_number(&self, rho_l: f64) -> Option<f64> {
        let (u, pv) = (self.reference_speed.value, self.vapour_pressure.value);
        (u > 0.0 && pv > 0.0 && rho_l > 0.0).then(|| (self.reference_pressure - pv) / (0.5 * rho_l * u * u))
    }

    /// What is wrong with the numbers, if anything (the vapour pressure may still be unknown,
    /// which [`crate::setup::Setup::issues`] reports with a fix).
    pub fn problem(&self) -> Option<String> {
        if let Some(p) = self.model.problem() {
            return Some(p);
        }
        if !(self.reference_pressure.is_finite() && self.reference_pressure > 0.0) {
            return Some("the reference pressure is an absolute pressure and must be above zero (101325 Pa at sea level)".into());
        }
        let bad = |r: &Resolved<f64>| !(r.value.is_finite() && r.value >= 0.0);
        if bad(&self.vapour_pressure) || bad(&self.reference_speed) || bad(&self.reference_length) {
            return Some("the vapour pressure, reference speed and reference length must be numbers of zero or more".into());
        }
        None
    }
}

/// Problems with the cavitation of physics `c` in `setup`, with fixes where there is an obvious
/// one (called by [`Setup::issues`] for a physics with cavitation).
pub fn issues(setup: &Setup, c: &Continuum) -> Vec<Issue> {
    let mut v = vec![];
    let Some(cv) = &c.cavitation else { return v };
    let node = NodePath::new(&["physics", &c.name, "cavitation"]);
    let set = |f: &dyn Fn(&mut Cavitation)| {
        let mut x = cv.clone();
        f(&mut x);
        json!({"physics": c.name, "cavitation": x})
    };
    if let Some(p) = cv.problem() {
        v.push(Issue::error(node.clone(), p).rule("cavitation.invalid"));
    }
    let (liquid, gas) = match &c.phases {
        Phases::FreeSurface { liquid, gas, .. } => (liquid.clone(), Some(gas.clone())),
        Phases::Single { material } => (material.clone(), None),
    };
    match &gas {
        None => {
            v.push(Issue::error(node.clone(), format!("cavitation needs the liquid and its vapour, but this physics has one fluid ({liquid})")).rule("cavitation.one_fluid").fix(
                format!("Make the phases {liquid} and {WATER_VAPOUR}"),
                "physics.set",
                json!({"name": c.name, "phases": {"type": "free_surface", "liquid": liquid, "gas": WATER_VAPOUR}}),
            ))
        }
        Some(g) => {
            if let Some(m) = setup.material(g).filter(|m| m.density > 0.1) {
                v.push(
                    Issue::warning(
                        node.clone(),
                        format!("the gas of a cavitating physics is the liquid's vapour, but \"{g}\" is {} kg/m³; water vapour at 20 °C is 0.0173 kg/m³", m.density),
                    )
                    .rule("cavitation.gas_not_vapour")
                    .fix(
                        format!("Use {WATER_VAPOUR}"),
                        "physics.set",
                        json!({"name": c.name, "phases": {"type": "free_surface", "liquid": liquid, "gas": WATER_VAPOUR}}),
                    ),
                );
            }
        }
    }
    let pv = cv.vapour_pressure.value;
    if pv <= 0.0 {
        v.push(
            Issue::error(node.clone(), format!("the vapour pressure of \"{liquid}\" is not known: give the material one, or set it here"))
                .rule("cavitation.vapour_pressure_unknown")
                .fix("Use water's, 2339 Pa (20 °C)", "cavitation.set", set(&|x| x.vapour_pressure = Resolved::user(2339.2))),
        );
    } else if cv.reference_pressure <= pv {
        v.push(
            Issue::error(
                node.clone(),
                format!(
                    "the reference pressure ({} absolute) is not above the vapour pressure ({pv}): the liquid boils at gauge pressure zero, outlets included",
                    In(cv.reference_pressure, "Pa"),
                    pv = In(pv, "Pa")
                ),
            )
            .rule("cavitation.reference_below_vapour")
            .fix("Use the atmosphere, 101325 Pa", "cavitation.set", set(&|x| x.reference_pressure = Cavitation::ATMOSPHERE)),
        );
    }
    if cv.model.needs_time_scale() && cv.reference_speed.value <= 0.0 {
        v.push(
            Issue::error(node.clone(), format!("the {} model scales its rates with the time L/U, but the reference speed is not known (there is no inlet)", cv.model.label()))
                .rule("cavitation.no_speed")
                .fix("Use Schnerr–Sauer, which needs no speed", "cavitation.set", set(&|x| x.model = CavitationModel::default())),
        );
    }
    if c.waves.is_some() {
        v.push(Issue::error(node.clone(), "waves and cavitation do not go together yet: the gas of a cavitating physics is the vapour, not air").rule("cavitation.waves").fix(
            "Remove the waves",
            "waves.set",
            json!({"physics": c.name, "waves": null}),
        ));
    }
    // (an ideal gas needs its heat: `physics.ideal_gas` comes first)
    if c.energy.is_some() && c.equation_of_state.is_constant_density() {
        v.push(Issue::error(node.clone(), "heat is not available with cavitation yet: the vapour pressure is that of the material's temperature").rule("cavitation.energy").fix(
            "Switch heat off",
            "energy.set",
            json!({"physics": c.name, "energy": null}),
        ));
    }
    if let Initial::CalmWater { .. } = c.initial {
        v.push(Issue::error(node.clone(), "a cavitating run starts full of liquid: start from a uniform velocity instead of calm water").rule("cavitation.calm_water").fix(
            "Start full of liquid at rest",
            "physics.set",
            json!({"name": c.name, "initial": {"type": "uniform", "velocity": [0.0, 0.0, 0.0]}}),
        ));
    }
    for r in setup.regions.iter().filter(|r| r.physics == c.name) {
        let open = r.boundaries.iter().any(|b| matches!(b.kind, BoundaryKind::Outlet { .. }));
        if !open {
            v.push(
                Issue::error(
                    NodePath::new(&["regions", &r.name]),
                    "a cavitating flow needs an outlet at a given pressure: the vapour takes room that the liquid must leave through, and the outlet fixes the pressure level",
                )
                .rule("cavitation.no_outlet"),
            );
        }
        for b in r.boundaries.iter() {
            if matches!(b.kind, BoundaryKind::CalmSea { .. } | BoundaryKind::WaveInlet) {
                v.push(
                    Issue::error(NodePath::new(&["regions", &r.name, &b.name]), "a cavitating flow has no free surface to open onto: use an outlet")
                        .rule("cavitation.open_sea")
                        .fix("Make it an outlet", "boundary.set", json!({"region": r.name, "name": b.name, "kind": {"type": "outlet", "pressure": 0.0}})),
                );
            }
        }
    }
    v
}

/// Vapour pressure of pure water at temperature `t` (K, 273.16 to 647.096), Pa: the
/// saturation-pressure equation of W. Wagner and A. Pruß, *International equations for the
/// saturation properties of ordinary water substance. Revised according to the International
/// Temperature Scale of 1990*, J. Phys. Chem. Ref. Data 22 (1993) 783–787 (IAPWS).
pub fn water_vapour_pressure(t: f64) -> f64 {
    const TC: f64 = 647.096;
    const PC: f64 = 22.064e6;
    const A: [f64; 6] = [-7.85951783, 1.84408259, -11.7866497, 22.6807411, -15.9618719, 1.80122502];
    let tau = 1.0 - t / TC;
    let s = A[0] * tau + A[1] * tau.powf(1.5) + A[2] * tau.powi(3) + A[3] * tau.powf(3.5) + A[4] * tau.powi(4) + A[5] * tau.powf(7.5);
    PC * (TC / t * s).exp()
}

/// Vapour pressure of sea water of salinity `s` (g/kg) at temperature `t` (K), Pa: the pure
/// water value times exp(−4.5818·10⁻⁴ S − 2.0443·10⁻⁶ S²) (K. G. Nayar, M. H. Sharqawy,
/// L. D. Banchik, J. H. Lienhard V, *Thermophysical properties of seawater: A review and new
/// correlations that include pressure dependence*, Desalination 390 (2016) 1–24, eq. 5).
pub fn sea_water_vapour_pressure(t: f64, s: f64) -> f64 {
    water_vapour_pressure(t) * (-4.5818e-4 * s - 2.0443e-6 * s * s).exp()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn defaults_serde_and_refresh() {
        let c: Cavitation = serde_json::from_str("{}").unwrap();
        assert_eq!(c, Cavitation::default());
        assert_eq!(c.model.id(), "schnerr_sauer");
        assert_eq!(c.reference_pressure, 101_325.0);
        // a model picked by id alone takes its default constants
        let k: Cavitation = serde_json::from_str(r#"{"model": {"type": "zwart"}, "vapour_pressure": 2339.2}"#).unwrap();
        assert_eq!(k.model, CavitationModel::from_id("zwart").unwrap());
        assert!(k.vapour_pressure.locked);
        for id in CavitationModel::IDS {
            let m = CavitationModel::from_id(id).unwrap();
            assert_eq!(m.id(), id);
            assert!(m.problem().is_none());
            let j = serde_json::to_string(&m).unwrap();
            assert_eq!(serde_json::from_str::<CavitationModel>(&j).unwrap(), m);
        }
        let mut c = Cavitation::default();
        c.refresh(("Water", Some(2339.2)), Some(10.0));
        assert_eq!((c.vapour_pressure.value, c.reference_speed.value), (2339.2, 10.0));
        // σ = (101325 − 2339.2) / (½ 998.2 · 10²)
        let sigma = c.cavitation_number(998.2).unwrap();
        assert!((sigma - 1.98329).abs() < 1e-4, "{sigma}");
        // a value you set stays
        c.vapour_pressure.set(1700.0);
        c.refresh(("Water", Some(2339.2)), Some(12.0));
        assert_eq!((c.vapour_pressure.value, c.reference_speed.value), (1700.0, 12.0));
        c.refresh(("Oil", None), None);
        assert_eq!(c.reference_speed.value, 0.0);
        assert!(c.cavitation_number(998.2).is_none());
        assert!(Cavitation { reference_pressure: -1.0, ..Cavitation::default() }.problem().is_some());
    }

    #[test]
    fn switching_cavitation_on_and_off_keeps_the_liquid() {
        use crate::setup::{material, templates::wind_tunnel, Phases, SetupEdit, WATER_VAPOUR};
        let mut s = wind_tunnel("foil.stl".into(), 1.0, 5.0, material("Water").unwrap());
        let on = |c| SetupEdit::SetCavitation { physics: "Fluid".into(), cavitation: c };
        s.apply(on(Some(Cavitation::default()))).unwrap();
        let p = s.physics.by_name("Fluid").unwrap();
        assert!(matches!(&p.phases, Phases::FreeSurface { liquid, gas, .. } if liquid == "Water" && gas == WATER_VAPOUR));
        let cv = p.cavitation.as_ref().unwrap();
        assert_eq!((cv.vapour_pressure.value, cv.reference_speed.value), (2339.2, 5.0));
        s.apply(on(None)).unwrap();
        let p = s.physics.by_name("Fluid").unwrap();
        assert!(p.cavitation.is_none());
        assert_eq!(p.phases, Phases::Single { material: "Water".into() });
        // a bad constant is refused with the reason
        let bad = Cavitation::new(CavitationModel::Kunz { evaporation: -1.0, condensation: 1.0 });
        assert!(s.apply(on(Some(bad))).unwrap_err().contains("constants"));
    }

    #[test]
    fn vapour_pressures() {
        assert!((water_vapour_pressure(293.15) - 2339.2).abs() < 0.5);
        assert!((sea_water_vapour_pressure(288.15, 35.0) - 1674.4).abs() < 1.0);
    }
}
