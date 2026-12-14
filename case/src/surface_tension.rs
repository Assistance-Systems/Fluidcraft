// SPDX-License-Identifier: AGPL-3.0-or-later
//! Surface tension of a free surface and the contact angle at walls ("Surface Tension Force"
//! with a "Contact Angle" at walls in STAR-CCM+, the "Surface tension coefficient" with "Wall
//! adhesion" in Fluent): the free surface pulls itself together like a stretched skin, with a
//! force per unit length σ, the surface tension coefficient of the liquid against the gas, and
//! meets a wall at the contact angle of the wall's wetting. It makes droplets round, holds a
//! meniscus up at a wall and gives the pressure jump σ/R across a cylindrical surface of radius
//! R (2σ/R across a sphere: the Young–Laplace law).
//!
//! What a user has to get right:
//! * σ belongs to the pair of fluids: water against air 0.0728 N/m at 20 °C, sea water of
//!   35 g/kg against air 0.0745 N/m at 15 °C ([`known`]).
//! * It matters for small pieces of liquid and slow flows. The Bond number Bo = Δρ g L²/σ
//!   (gravity against surface tension), the Weber number We = ρ U² L/σ (inertia against it) and
//!   the capillary number Ca = μ U/σ (viscous forces against it) say how much: below about 1
//!   surface tension shapes the flow (droplets, bubbles, capillary rise, thin jets), above about
//!   1000 it hardly changes it (a ship's waves). R. Clift, J. R. Grace & M. E. Weber, *Bubbles,
//!   Drops, and Particles*, Academic Press 1978, ch. 1–2; P.-G. de Gennes, F. Brochard-Wyart &
//!   D. Quéré, *Capillarity and Wetting Phenomena*, Springer 2004, ch. 1 (the capillary length
//!   √(σ/(Δρ g)), 2.7 mm for water).
//! * Cells: the curvature of the surface comes from how the volume fraction changes from cell
//!   to cell, so a droplet or bubble needs about 10 to 20 cells across its radius.
//! * Time step: capillary waves on the smallest cells limit it to
//!   Δt < √(ρ_avg Δx³/(2π σ)) (J. U. Brackbill, D. B. Kothe & C. Zemach 1992; F. Denner & B. G. M.
//!   van Wachem 2015). The automatic time step keeps it; a fixed one is checked by the advisor.
//! * The contact angle is measured through the liquid, between the wall and the free surface:
//!   below 90° the liquid wets the wall (water on clean glass, a few degrees), above 90° it does
//!   not (water on PTFE, about 110°); at 90° the surface meets the wall square, as without wall
//!   adhesion. It is set per wall boundary ([`crate::setup::Boundary::contact_angle`]).
//!
//! The solver side is `fluidcraft_fv::vof::surface_tension`; its documentation has the model
//! (continuum surface force with balanced-force face fluxes) and its sources.

use crate::issue::{Issue, NodePath};
use crate::resolved::{Input, Resolved};
use crate::setup::{BoundaryKind, Continuum, Phases, Region, Setup};
use serde::{Deserialize, Serialize};
use serde_json::json;

/// Water against air at 20 °C, N/m: the value usually quoted, 72.8 mN/m. The IAPWS correlation
/// ([`water_surface_tension`]) gives 72.74 mN/m; the difference, 0.1 %, is far below what a run
/// resolves.
pub const WATER_AIR: f64 = 0.0728;

/// Sea water of 35 g/kg against air at 15 °C, N/m ([`sea_water_surface_tension`]).
pub const SEA_WATER_AIR: f64 = 0.0745;

/// The contact angle of a wall without one, degrees: the free surface meets the wall square.
pub const DEFAULT_CONTACT_ANGLE: f64 = 90.0;

/// Surface tension of a physics' free surface. See the module documentation.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct SurfaceTension {
    /// Surface tension coefficient σ of the liquid against the gas, N/m ("Surface tension
    /// coefficient"). Automatic: the known value of the pair ([`known`]); 0 while it is not
    /// known.
    #[serde(default = "SurfaceTension::unknown_coefficient")]
    pub coefficient: Resolved<f64>,
}

impl Default for SurfaceTension {
    fn default() -> Self {
        SurfaceTension { coefficient: Self::unknown_coefficient() }
    }
}

impl SurfaceTension {
    /// Surface tension with coefficient `sigma` N/m, set by the user.
    pub fn with(sigma: f64) -> SurfaceTension {
        SurfaceTension { coefficient: Resolved::user(sigma) }
    }

    pub fn unknown_coefficient() -> Resolved<f64> {
        Resolved::auto(0.0, "surface_tension.coefficient", "the known value of the liquid against the gas (not known yet)", vec![])
    }

    /// Bring the automatic coefficient up to date for the free surface of liquid `liquid` under
    /// gas `gas` (None: the physics has one fluid).
    pub fn refresh(&mut self, pair: Option<(&str, &str)>) {
        let auto = match pair {
            Some((l, g)) => match known(l, g) {
                Some((sigma, from)) => Resolved::auto(
                    sigma,
                    "surface_tension.coefficient",
                    format!("the surface tension of {l} against {g}: {from}"),
                    vec![Input::new("liquid", l).at(NodePath::new(&["materials", l])), Input::new("gas", g).at(NodePath::new(&["materials", g]))],
                ),
                None => Resolved::auto(
                    0.0,
                    "surface_tension.coefficient",
                    format!("the surface tension of {l} against {g}: not known for this pair, so set it"),
                    vec![Input::new("liquid", l), Input::new("gas", g)],
                ),
            },
            None => Self::unknown_coefficient(),
        };
        self.coefficient.refresh(auto);
    }

    /// What is wrong with the numbers, if anything (the coefficient may still be unknown, which
    /// [`issues`] reports with a fix).
    pub fn problem(&self) -> Option<String> {
        let s = self.coefficient.value;
        (!(s.is_finite() && s >= 0.0)).then(|| "the surface tension coefficient is a force per length in N/m and must be zero or more (water against air: 0.0728 N/m)".to_string())
    }
}

/// The surface tension coefficient of liquid `liquid` against gas `gas` (built-in material
/// names, any case), N/m, and where the value comes from; None for a pair it does not know.
/// Water and sea water against air or water vapour (the gas hardly matters for water: IAPWS
/// gives σ against its vapour, and air at atmospheric pressure changes it by less than 0.1 %).
pub fn known(liquid: &str, gas: &str) -> Option<(f64, &'static str)> {
    let is = |a: &str, b: &str| a.eq_ignore_ascii_case(b);
    let gas_ok = is(gas, "Air") || is(gas, crate::setup::WATER_VAPOUR);
    if !gas_ok {
        return None;
    }
    if is(liquid, "Water") {
        Some((
            WATER_AIR,
            "72.8 mN/m at 20 °C (IAPWS R1-76(2014), after N. B. Vargaftik, B. N. Volkov & L. D. Voljak, J. Phys. Chem. Ref. Data 12 (1983) 817–820, gives 72.74 mN/m)",
        ))
    } else if is(liquid, "Sea water") {
        Some((
            SEA_WATER_AIR,
            "74.5 mN/m for 35 g/kg at 15 °C (K. G. Nayar, D. Panchanathan, G. H. McKinley & J. H. Lienhard V, Surface tension of seawater, J. Phys. Chem. Ref. Data 43 (2014) 043103)",
        ))
    } else {
        None
    }
}

/// Surface tension of pure water against its vapour at temperature `t` (K, 273.16 to
/// 647.096), N/m: σ = B τ^μ (1 + b τ), τ = 1 − T/T_c, with B = 235.8 mN/m, b = −0.625,
/// μ = 1.256 and T_c = 647.096 K (IAPWS R1-76(2014), Revised Release on Surface Tension of
/// Ordinary Water Substance; Vargaftik, Volkov & Voljak 1983).
pub fn water_surface_tension(t: f64) -> f64 {
    const TC: f64 = 647.096;
    let tau = 1.0 - t / TC;
    235.8e-3 * tau.powf(1.256) * (1.0 - 0.625 * tau)
}

/// Surface tension of sea water of salinity `s` (g/kg) at temperature `t` (K) against air,
/// N/m: the pure water value times 1 + 3.766·10⁻⁴ S + 2.347·10⁻⁶ S (T − 273.15) (Nayar,
/// Panchanathan, McKinley & Lienhard 2014, valid from 1 to 92 °C and 0 to 131 g/kg).
pub fn sea_water_surface_tension(t: f64, s: f64) -> f64 {
    water_surface_tension(t) * (1.0 + 3.766e-4 * s + 2.347e-6 * s * (t - 273.15))
}

/// The Weber number ρ U² L/σ: inertia against surface tension.
pub fn weber(rho: f64, u: f64, l: f64, sigma: f64) -> f64 {
    rho * u * u * l / sigma
}

/// The Bond (Eötvös) number Δρ g L²/σ: gravity against surface tension.
pub fn bond(delta_rho: f64, g: f64, l: f64, sigma: f64) -> f64 {
    delta_rho * g * l * l / sigma
}

/// The capillary number μ U/σ: viscous forces against surface tension.
pub fn capillary_number(mu: f64, u: f64, sigma: f64) -> f64 {
    mu * u / sigma
}

/// The capillary length √(σ/(Δρ g)), m: the size below which surface tension beats gravity
/// (a meniscus at a wall is about this high).
pub fn capillary_length(sigma: f64, delta_rho: f64, g: f64) -> f64 {
    (sigma / (delta_rho * g)).sqrt()
}

/// The largest stable time step of capillary waves on cells of size `dx`,
/// √(ρ_avg Δx³/(2π σ)) with ρ_avg the mean of the two densities, s (Brackbill, Kothe & Zemach
/// 1992; Denner & van Wachem 2015).
pub fn capillary_time_step(rho_liquid: f64, rho_gas: f64, dx: f64, sigma: f64) -> f64 {
    let rho_avg = 0.5 * (rho_liquid + rho_gas);
    (rho_avg * dx.powi(3) / (2.0 * std::f64::consts::PI * sigma)).sqrt()
}

/// Bring the automatic coefficients of every physics with surface tension up to date
/// (called by [`Setup::refresh_auto`]).
pub fn refresh(setup: &mut Setup) {
    for c in setup.physics.0.iter_mut() {
        let pair = match &c.phases {
            Phases::FreeSurface { liquid, gas, .. } => Some((liquid.clone(), gas.clone())),
            Phases::Single { .. } => None,
        };
        if let Some(st) = c.surface_tension.as_mut() {
            st.refresh(pair.as_ref().map(|(l, g)| (l.as_str(), g.as_str())));
        }
    }
}

/// Problems with the surface tension of physics `c`, with fixes (called by
/// [`Setup::issues`] for a physics with surface tension).
pub fn issues(_setup: &Setup, c: &Continuum) -> Vec<Issue> {
    let mut v = vec![];
    let Some(st) = &c.surface_tension else {
        return v;
    };
    let node = NodePath::new(&["physics", &c.name, "surface_tension"]);
    if let Some(p) = st.problem() {
        v.push(Issue::error(node.clone(), p).rule("surface_tension.invalid"));
        return v;
    }
    let (liquid, gas) = match &c.phases {
        Phases::FreeSurface { liquid, gas, .. } => (liquid.clone(), gas.clone()),
        Phases::Single { material } => {
            v.push(
                Issue::error(node.clone(), format!("surface tension acts on a free surface, but this physics has one fluid ({material})")).rule("surface_tension.one_fluid").fix(
                    format!("Make the phases {material} and {}", crate::multiphase::DEFAULT_GAS),
                    "physics.set",
                    json!({"name": c.name, "phases": {"type": "free_surface", "liquid": material, "gas": crate::multiphase::DEFAULT_GAS}}),
                ),
            );
            return v;
        }
    };
    if st.coefficient.value <= 0.0 {
        v.push(Issue::error(node.clone(), format!("the surface tension of {liquid} against {gas} is not known: set the coefficient (N/m)")).rule("surface_tension.unknown").fix(
            "Use water against air's, 0.0728 N/m (20 °C)",
            "surface_tension.set",
            json!({"physics": c.name, "surface_tension": SurfaceTension::with(WATER_AIR)}),
        ));
    }
    if c.multiphase.is_some() {
        v.push(
            Issue::error(node.clone(), "surface tension works on one liquid under one gas for now: with more fluids every pair of them would need its own coefficient")
                .rule("surface_tension.multiphase")
                .fix("Switch surface tension off", "surface_tension.set", json!({"physics": c.name, "surface_tension": null})),
        );
    }
    v
}

/// Problems with the contact angles of region `r`'s boundaries (tree node `node`): an angle
/// outside 0° to 180°, on a boundary that is not a wall, or on a physics without surface
/// tension (called by [`Setup::issues`] for every region).
pub fn region_issues(setup: &Setup, r: &Region, node: &NodePath) -> Vec<Issue> {
    let mut v = vec![];
    let phys = setup.physics.by_name(&r.physics);
    for b in r.boundaries.iter() {
        let Some(angle) = b.contact_angle else {
            continue;
        };
        let bn = node.child(&b.name);
        let reset = json!({"region": r.name, "name": b.name, "angle": null});
        if !(angle.is_finite() && (0.0..=180.0).contains(&angle)) {
            v.push(
                Issue::error(
                    bn,
                    format!("boundary \"{}\": the contact angle is {angle}°, but it lies between 0° (the liquid spreads over the wall) and 180° (it does not touch it)", b.name),
                )
                .rule("boundary.contact_angle_invalid")
                .fix("Use 90° (the surface meets the wall square)", "boundary.contact_angle", reset),
            );
            continue;
        }
        if !matches!(b.kind, BoundaryKind::Wall { .. }) {
            v.push(Issue::warning(bn, format!("boundary \"{}\" has a contact angle but is not a wall; it is ignored", b.name)).rule("boundary.contact_angle_kind").fix(
                "Remove the contact angle",
                "boundary.contact_angle",
                reset,
            ));
            continue;
        }
        if !phys.is_some_and(|c| c.surface_tension.is_some()) {
            let mut i = Issue::warning(bn, format!("boundary \"{}\" has a contact angle of {angle}°, but physics \"{}\" has no surface tension; it is ignored", b.name, r.physics))
                .rule("boundary.contact_angle_unused");
            i = if phys.is_some_and(|c| c.free_surface()) {
                i.fix("Switch surface tension on", "surface_tension.set", json!({"physics": r.physics, "surface_tension": {}}))
            } else {
                i.fix("Remove the contact angle", "boundary.contact_angle", reset)
            };
            v.push(i);
        }
    }
    v
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn known_pairs_and_property_correlations() {
        // IAPWS at 20 °C: 72.74 mN/m; at 15 °C 73.49 mN/m
        assert!((water_surface_tension(293.15) - 0.07274).abs() < 2e-5);
        assert!((water_surface_tension(288.15) - 0.07349).abs() < 2e-5);
        // Nayar et al. (2014) at 35 g/kg and 15 °C: 74.54 mN/m
        assert!((sea_water_surface_tension(288.15, 35.0) - 0.07454).abs() < 2e-5);
        assert!((SEA_WATER_AIR - sea_water_surface_tension(288.15, 35.0)).abs() < 1e-4);
        assert!((WATER_AIR - water_surface_tension(293.15)).abs() < 1e-4);
        assert_eq!(known("water", "air").unwrap().0, WATER_AIR);
        assert_eq!(known("Sea water", "Water vapour").unwrap().0, SEA_WATER_AIR);
        assert!(known("Oil", "Air").is_none() && known("Water", "Helium").is_none());
        // water's capillary length is about 2.7 mm
        let lc = capillary_length(WATER_AIR, 998.2 - 1.225, 9.81);
        assert!((lc - 2.73e-3).abs() < 0.02e-3, "{lc}");
        // Brackbill's limit for 1 mm cells of water and air: about 1 ms
        let dt = capillary_time_step(998.2, 1.225, 1e-3, WATER_AIR);
        assert!((dt - 1.0452e-3).abs() < 0.001e-3, "{dt}");
        assert!((weber(1000.0, 1.0, 0.01, 0.07) - 142.857).abs() < 1e-3);
        assert!((bond(1000.0, 10.0, 0.01, 0.1) - 10.0).abs() < 1e-12);
        assert!((capillary_number(1e-3, 0.1, 0.05) - 2e-3).abs() < 1e-15);
    }

    #[test]
    fn defaults_serde_and_refresh() {
        let s: SurfaceTension = serde_json::from_str("{}").unwrap();
        assert_eq!(s, SurfaceTension::default());
        assert!(s.coefficient.is_auto() && s.coefficient.value == 0.0);
        let mut s = SurfaceTension::default();
        s.refresh(Some(("Water", "Air")));
        assert_eq!(s.coefficient.value, WATER_AIR);
        assert!(s.coefficient.explain("σ").contains("IAPWS"));
        s.refresh(Some(("Oil", "Air")));
        assert_eq!(s.coefficient.value, 0.0);
        // a value you set stays, and reads from a bare number
        let u: SurfaceTension = serde_json::from_str(r#"{"coefficient": 0.03}"#).unwrap();
        assert!(u.coefficient.locked);
        let mut u2 = u.clone();
        u2.refresh(Some(("Water", "Air")));
        assert_eq!(u2.coefficient.value, 0.03);
        assert!(SurfaceTension::with(-1.0).problem().is_some());
        assert!(SurfaceTension::with(0.07).problem().is_none());
    }

    fn rules(s: &Setup) -> Vec<(String, Option<String>)> {
        s.issues().into_iter().map(|i| (i.rule, i.fix.map(|f| f.command))).collect()
    }

    #[test]
    fn commands_switch_it_on_and_the_case_check_finds_what_is_missing() {
        use crate::setup::{material, templates::wind_tunnel, SetupEdit};
        let mut s = wind_tunnel("drop.stl".into(), 1.0, 0.1, material("Water").unwrap());
        // a contact angle without surface tension is ignored, and the check says so
        let region = s.regions.get(0).unwrap().name.clone();
        let angle_at = |a: Option<f64>| SetupEdit::SetContactAngle { region: region.clone(), name: "Part surface".into(), angle: a };
        s.apply(angle_at(Some(60.0))).unwrap();
        assert!(rules(&s).iter().any(|r| r.0 == "boundary.contact_angle_unused"));
        // on: the one-fluid physics becomes water under air, with water's σ
        let on = |st| SetupEdit::SetSurfaceTension { physics: "Fluid".into(), surface_tension: st };
        s.apply(on(Some(SurfaceTension::default()))).unwrap();
        let p = s.physics.by_name("Fluid").unwrap();
        assert!(matches!(&p.phases, Phases::FreeSurface { liquid, gas, .. } if liquid == "Water" && gas == "Air"));
        let st = p.surface_tension.as_ref().unwrap();
        assert_eq!(st.coefficient.value, WATER_AIR);
        assert!(st.coefficient.is_auto());
        assert!(!rules(&s).iter().any(|r| r.0.starts_with("boundary.contact_angle")));
        // gravity may be off with surface tension (a droplet in weightlessness)
        s.apply(SetupEdit::SetPhysics {
            name: "Fluid".into(),
            time: None,
            turbulence: None,
            wall_treatment: None,
            gravity: None,
            gravity_off: true,
            phases: None,
            initial: None,
            equation_of_state: None,
            reference_pressure: None,
        })
        .unwrap();
        assert!(s.physics.by_name("Fluid").unwrap().gravity.is_none());
        assert!(!rules(&s).iter().any(|r| r.0 == "physics.vof_gravity"));
        // a bad angle, or one on an inlet, is refused
        assert!(s.apply(angle_at(Some(200.0))).unwrap_err().contains("degrees"));
        let inlet = SetupEdit::SetContactAngle { region: region.clone(), name: "Inlet".into(), angle: Some(30.0) };
        assert!(s.apply(inlet).unwrap_err().contains("not a wall"));
        // an unknown pair has no σ: the check offers water's
        s.physics.0[0].phases = Phases::FreeSurface { liquid: "Water".into(), gas: "Helium".into(), compressible_gas: false };
        s.refresh_auto();
        let r = rules(&s);
        assert!(r.iter().any(|x| x.0 == "surface_tension.unknown" && x.1.as_deref() == Some("surface_tension.set")));
        // more fluids: not yet
        s.physics.0[0].phases = Phases::FreeSurface { liquid: "Water".into(), gas: "Air".into(), compressible_gas: false };
        s.physics.0[0].multiphase = Some(crate::multiphase::Multiphase::layer("Water", 0.0, 0.1));
        s.refresh_auto();
        assert!(rules(&s).iter().any(|x| x.0 == "surface_tension.multiphase"));
        // off: the coefficient goes, the fluids stay
        s.physics.0[0].multiphase = None;
        s.apply(on(None)).unwrap();
        assert!(s.physics.by_name("Fluid").unwrap().surface_tension.is_none());
        assert!(s.physics.by_name("Fluid").unwrap().free_surface());
        // the command's JSON form
        let e: SetupEdit = serde_json::from_value(json!({"command": "surface_tension.set", "physics": "Fluid", "surface_tension": {"coefficient": 0.05}})).unwrap();
        assert_eq!(e.id(), "surface_tension.set");
        let e: SetupEdit = serde_json::from_value(json!({"command": "boundary.contact_angle", "region": "Tunnel", "name": "Part surface", "angle": 120.0})).unwrap();
        assert_eq!(e.id(), "boundary.contact_angle");
    }

    #[test]
    fn rotating_zones_are_taken_in_free_surface_physics_and_actuator_lines_refused() {
        use crate::setup::{material, templates::wind_tunnel, SetupEdit};
        let mut s = wind_tunnel("prop.stl".into(), 1.0, 1.0, material("Water").unwrap());
        let region = s.regions.get(0).unwrap().name.clone();
        let zone = |name: &str, model: serde_json::Value| -> crate::zones::PhysicsZone {
            serde_json::from_value(json!({
                "name": name,
                "shape": {"type": "cylinder", "centre": [0.0, 0.0, 0.0], "axis": [1.0, 0.0, 0.0], "radius": 0.2, "length": 0.1},
                "model": model
            }))
            .unwrap()
        };
        s.apply(SetupEdit::AddZone { region: region.clone(), zone: zone("Rotor", json!({"type": "rotating", "rpm": 600.0})) }).unwrap();
        s.apply(SetupEdit::SetSurfaceTension { physics: "Fluid".into(), surface_tension: Some(SurfaceTension::default()) }).unwrap();
        assert!(s.physics.by_name("Fluid").unwrap().free_surface());
        // a rotating zone, frozen rotor or sliding mesh, is solved with the free surface
        let at_zone = |s: &crate::setup::Setup, name: &str| -> Vec<String> {
            let node = format!("regions/{region}/zones/{name}");
            s.issues().into_iter().filter(|i| i.node.0 == node && i.severity == crate::issue::Severity::Error).map(|i| i.rule).collect()
        };
        assert!(at_zone(&s, "Rotor").is_empty(), "{:?}", at_zone(&s, "Rotor"));
        assert!(!rules(&s).iter().any(|x| x.0 == "zone.rotating_free_surface"));
        // an actuator line is not, with a fix that deletes it
        let line = json!({"type": "actuator_line", "rpm": 600.0, "hub_radius": 0.02});
        s.apply(SetupEdit::AddZone { region: region.clone(), zone: zone("Line", line) }).unwrap();
        let i = s.issues().into_iter().find(|i| i.rule == "zone.actuator_line_free_surface").unwrap();
        assert_eq!(i.node.0, format!("regions/{region}/zones/Line"));
        let fix = i.fix.unwrap();
        assert_eq!(fix.command, "setup.delete");
        let del: SetupEdit =
            serde_json::from_value(json!({"command": fix.command, "kind": fix.params["kind"], "name": fix.params["name"], "region": fix.params["region"]})).unwrap();
        s.apply(del).unwrap();
        assert!(!rules(&s).iter().any(|x| x.0 == "zone.actuator_line_free_surface"));
    }
}
