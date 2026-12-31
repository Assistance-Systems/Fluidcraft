// SPDX-License-Identifier: AGPL-3.0-or-later
//! Solidification and melting of a fluid material by the enthalpy–porosity method
//! (STAR-CCM+: "Melting-Solidification"; Fluent: "Solidification & Melting").
//!
//! The material is one continuum that is liquid above its liquidus temperature T_l, solid
//! below its solidus T_s, and a mushy mixture in between. The liquid fraction β follows the
//! temperature linearly between the two (Voller & Prakash 1987, Int. J. Heat Mass Transfer 30,
//! 1709–1719):
//!
//! β = 0 for T ≤ T_s, β = (T − T_s)/(T_l − T_s) for T_s < T < T_l, β = 1 for T ≥ T_l.
//!
//! The energy equation carries the latent heat L as a source, −ρ L ∂β/∂t, and the solid is held
//! still by a Carman–Kozeny sink in the momentum equations, −A_mush (1−β)²/(β³+ε) u, which
//! treats the mushy zone as a porous medium whose permeability vanishes as it solidifies
//! (Brent, Voller & Reid 1988, Numer. Heat Transfer 13, 297–318). The constant A_mush (the
//! "mushy-zone constant") sets how fast the flow stops in the mushy zone; published values
//! span about 10⁴ to 10⁸ kg/(m³·s), and the shape of the front depends on it (Shmueli, Ziskind
//! & Letan 2010, Int. J. Heat Mass Transfer 53, 4082–4091). The automatic value is
//! Brent et al.'s 1.6 × 10⁶ kg/(m³·s), which they used for gallium melting.
//!
//! A pure substance (gallium, tin, water) melts at one temperature. The method needs a range
//! over which β goes from 0 to 1, so a material whose liquidus equals its solidus gets the
//! small range [`AUTO_MELTING_RANGE`] above its melting point ([`PhaseChange::melting_range`]).
//!
//! The solid may have its own density, conductivity and specific heat; left out, they are the
//! liquid's. The solid density changes only the heat the solid stores (ρ_s c_s per unit
//! volume): the flow keeps the liquid's density, so the volume change on melting (shrinkage)
//! is not modelled.
//!
//! The finite-volume solver implements it in `fluidcraft_fv::phase_change`. For users:
//! docs/models/solidification-melting.md.

use crate::issue::{Issue, NodePath};
use crate::setup::{Continuum, Phases, Setup, Time};
use crate::thermal::ThermalProperties;
use crate::units::In;
use serde::{Deserialize, Serialize};
use serde_json::json;

/// The automatic mushy-zone constant A_mush, kg/(m³·s): the value Brent, Voller & Reid (1988,
/// Numer. Heat Transfer 13, 297–318) used for the melting of gallium in a side-heated cavity.
pub const AUTO_MUSHY_CONSTANT: f64 = 1.6e6;

/// The small number ε in the Carman–Kozeny sink A_mush (1−β)²/(β³+ε), which keeps it finite in
/// the solid (β = 0). Brent et al. (1988) used 10⁻³.
pub const CARMAN_KOZENY_EPSILON: f64 = 1e-3;

/// The melting range a pure substance (liquidus = solidus) gets, K: the liquid fraction goes
/// from 0 at the melting point to 1 this much above it. A FluidCraft numerical choice, small
/// against any temperature difference that drives melting or freezing; the latent heat is
/// released over it.
pub const AUTO_MELTING_RANGE: f64 = 0.01;

/// The usual range of the mushy-zone constant in published enthalpy–porosity work,
/// kg/(m³·s). Outside it the advisor warns.
pub const USUAL_MUSHY_CONSTANTS: (f64, f64) = (1e4, 1e8);

/// A fluid material that melts and solidifies (enthalpy–porosity method).
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct PhaseChange {
    /// Solidus temperature T_s, K: below it the material is solid.
    pub solidus: f64,
    /// Liquidus temperature T_l, K: above it the material is liquid. Equal to the solidus for a
    /// pure substance, which then melts over [`AUTO_MELTING_RANGE`] above it.
    pub liquidus: f64,
    /// Latent heat of fusion L, J/kg (gallium 80 160, water 334 000).
    pub latent_heat: f64,
    /// Mushy-zone constant A_mush, kg/(m³·s): how hard the Carman–Kozeny sink stops the flow
    /// as the material solidifies (None: automatic, [`AUTO_MUSHY_CONSTANT`]).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub mushy_constant: Option<f64>,
    /// Density of the solid, kg/m³ (None: the liquid's). Only the heat the solid stores uses
    /// it: the volume change on melting is not modelled.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub solid_density: Option<f64>,
    /// Thermal conductivity of the solid, W/(m·K) (None: the liquid's).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub solid_conductivity: Option<f64>,
    /// Specific heat of the solid, J/(kg·K) (None: the liquid's).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub solid_specific_heat: Option<f64>,
}

impl PhaseChange {
    /// A pure substance that melts at `melting_point` K with latent heat `latent_heat` J/kg; the
    /// solid has the liquid's properties and the mushy-zone constant is automatic.
    pub fn pure(melting_point: f64, latent_heat: f64) -> PhaseChange {
        PhaseChange::range(melting_point, melting_point, latent_heat)
    }

    /// A material (an alloy, a paraffin) that melts between `solidus` and `liquidus` K.
    pub fn range(solidus: f64, liquidus: f64, latent_heat: f64) -> PhaseChange {
        PhaseChange {
            solidus,
            liquidus,
            latent_heat,
            mushy_constant: None,
            solid_density: None,
            solid_conductivity: None,
            solid_specific_heat: None,
        }
    }

    /// True for a pure substance: the liquidus is the solidus.
    pub fn is_pure(&self) -> bool {
        self.liquidus <= self.solidus
    }

    /// The temperatures (K) between which the liquid fraction goes from 0 to 1: the solidus and
    /// the liquidus, or for a pure substance its melting point and [`AUTO_MELTING_RANGE`]
    /// above it.
    pub fn melting_range(&self) -> (f64, f64) {
        if self.is_pure() {
            (self.solidus, self.solidus + AUTO_MELTING_RANGE)
        } else {
            (self.solidus, self.liquidus)
        }
    }

    /// The melting temperature that drives melting and freezing, K: the middle of the
    /// melting range (the melting point of a pure substance).
    pub fn melting_temperature(&self) -> f64 {
        if self.is_pure() {
            self.solidus
        } else {
            0.5 * (self.solidus + self.liquidus)
        }
    }

    /// The mushy-zone constant A_mush, kg/(m³·s): as set, or [`AUTO_MUSHY_CONSTANT`].
    pub fn mushy_constant(&self) -> f64 {
        self.mushy_constant
            .filter(|a| a.is_finite() && *a > 0.0)
            .unwrap_or(AUTO_MUSHY_CONSTANT)
    }

    /// The liquid fraction at temperature `t` K, linear across the melting range (Voller &
    /// Prakash 1987).
    pub fn liquid_fraction(&self, t: f64) -> f64 {
        let (ts, tl) = self.melting_range();
        if t <= ts {
            0.0
        } else if t >= tl {
            1.0
        } else {
            (t - ts) / (tl - ts)
        }
    }

    /// The Carman–Kozeny sink coefficient per unit volume at liquid fraction `beta`,
    /// A_mush (1−β)²/(β³+ε), kg/(m³·s) (Brent, Voller & Reid 1988, eq. 8).
    pub fn sink(&self, beta: f64) -> f64 {
        let b = beta.clamp(0.0, 1.0);
        self.mushy_constant() * (1.0 - b).powi(2) / (b.powi(3) + CARMAN_KOZENY_EPSILON)
    }

    /// The solid's density, kg/m³, given the liquid's.
    pub fn solid_density(&self, liquid: f64) -> f64 {
        self.solid_density.unwrap_or(liquid)
    }

    /// The solid's conductivity, W/(m·K), given the liquid's properties.
    pub fn solid_conductivity(&self, liquid: &ThermalProperties) -> f64 {
        self.solid_conductivity.unwrap_or(liquid.conductivity)
    }

    /// The solid's specific heat, J/(kg·K), given the liquid's properties.
    pub fn solid_specific_heat(&self, liquid: &ThermalProperties) -> f64 {
        self.solid_specific_heat.unwrap_or(liquid.specific_heat)
    }

    /// The Stefan number Ste = c ΔT / L of a temperature difference `delta_t` K (between a
    /// heated or cooled wall and the melting point) for a phase of specific heat `specific_heat`
    /// J/(kg·K): sensible against latent heat. Small Ste (metals, about 0.01–0.1) means a slow
    /// front.
    pub fn stefan(&self, specific_heat: f64, delta_t: f64) -> f64 {
        specific_heat * delta_t.abs() / self.latent_heat
    }

    /// What is wrong with the numbers, if anything.
    pub fn problem(&self) -> Option<String> {
        let t_ok = |t: f64| t.is_finite() && t > 0.0;
        if !t_ok(self.solidus) || !t_ok(self.liquidus) {
            return Some("the solidus and liquidus temperatures are in kelvin and must be above zero (gallium melts at 302.78 K)".into());
        }
        if self.liquidus < self.solidus {
            return Some(format!(
                "the liquidus ({}) must be at or above the solidus ({}): the material is liquid above the liquidus and solid below the solidus",
                In(self.liquidus, "K"),
                In(self.solidus, "K")
            ));
        }
        if !(self.latent_heat.is_finite() && self.latent_heat > 0.0) {
            return Some(
                "the latent heat must be above zero (J/kg; gallium 80 160, water 334 000)".into(),
            );
        }
        let bad = |v: Option<f64>| v.is_some_and(|v| !(v.is_finite() && v > 0.0));
        if bad(self.mushy_constant) {
            return Some(
                "the mushy-zone constant must be above zero (kg/(m³·s)), or left automatic (1.6e6)"
                    .into(),
            );
        }
        if bad(self.solid_density) || bad(self.solid_conductivity) || bad(self.solid_specific_heat)
        {
            return Some("the solid's density, conductivity and specific heat must be above zero, or left out (the liquid's values)".into());
        }
        None
    }

    /// Where the melting range comes from, in plain words.
    pub fn explain_range(&self) -> String {
        let (ts, tl) = self.melting_range();
        let (ts, tl) = (In(ts, "K"), In(tl, "K"));
        if self.is_pure() {
            format!(
                "melts between {ts} and {tl}: a pure substance (liquidus = solidus) gets a melting range of {AUTO_MELTING_RANGE} K above its melting point, a FluidCraft numerical choice (the enthalpy–porosity method needs a range over which the liquid fraction goes from 0 to 1)"
            )
        } else {
            format!("melts between the solidus {ts} and the liquidus {tl}, the liquid fraction rising linearly between them (Voller & Prakash 1987)")
        }
    }

    /// Where the mushy-zone constant comes from, in plain words.
    pub fn explain_mushy_constant(&self) -> String {
        match self.mushy_constant.filter(|a| a.is_finite() && *a > 0.0) {
            Some(a) => format!("A_mush = {a:.3e} kg/(m³·s), set by you"),
            None => format!(
                "A_mush = {AUTO_MUSHY_CONSTANT:.1e} kg/(m³·s), automatic: the value Brent, Voller & Reid (1988, Numer. Heat Transfer 13, 297–318) used for gallium melting"
            ),
        }
    }

    /// A copy with the optional values that are wrong set back to automatic and the solidus
    /// and liquidus in order: the one-click fix of [`issues`]. None when the required numbers
    /// themselves are wrong.
    pub fn repaired(&self) -> Option<PhaseChange> {
        let ok = |v: Option<f64>| v.filter(|v| v.is_finite() && *v > 0.0);
        let mut p = PhaseChange {
            mushy_constant: ok(self.mushy_constant),
            solid_density: ok(self.solid_density),
            solid_conductivity: ok(self.solid_conductivity),
            solid_specific_heat: ok(self.solid_specific_heat),
            ..*self
        };
        if p.liquidus < p.solidus {
            std::mem::swap(&mut p.solidus, &mut p.liquidus);
        }
        p.problem().is_none().then_some(p)
    }
}

/// Gallium as Brent, Voller & Reid (1988, Numer. Heat Transfer 13, 297–318, Table 1) give it
/// for the melting experiment of Gau & Viskanta (1986): melting point 302.78 K as tabulated
/// there (gallium melts at 29.76 °C, 302.91 K), latent heat 80 160 J/kg, density 6093 kg/m³,
/// viscosity 1.81 × 10⁻³ Pa·s, specific heat 381.5 J/(kg·K), conductivity 32 W/(m·K),
/// thermal expansion 1.2 × 10⁻⁴ 1/K; the solid has the liquid's properties. For tests and the
/// validation cases; it is not in the material library.
pub fn gallium() -> crate::setup::Material {
    crate::setup::Material {
        name: "Gallium".into(),
        density: 6093.0,
        viscosity: 1.81e-3,
        thermal: Some(ThermalProperties {
            specific_heat: 381.5,
            conductivity: 32.0,
            expansion: 1.2e-4,
        }),
        sutherland: None,
        vapour_pressure: None,
        non_newtonian: None,
        phase_change: Some(PhaseChange::pure(302.78, 80_160.0)),
        laws: Default::default(),
        provenance: Default::default(),
    }
}

/// The materials of physics `c`: the single fluid, or the liquid and the gas.
fn materials_of(c: &Continuum) -> Vec<&str> {
    match &c.phases {
        Phases::Single { material } => vec![material.as_str()],
        Phases::FreeSurface { liquid, gas, .. } => vec![liquid.as_str(), gas.as_str()],
    }
}

/// Problems with the phase change of the materials the physics use, with fixes: its numbers,
/// and that it needs heat, a transient run, one constant-density fluid.
pub fn issues(setup: &Setup) -> Vec<Issue> {
    let mut v = vec![];
    let mut seen: Vec<String> = vec![];
    for c in setup.physics.iter() {
        let node = NodePath::new(&["physics", &c.name]);
        for name in materials_of(c) {
            let Some(mat) = setup.material(name) else {
                continue;
            };
            let Some(pc) = mat.phase_change else { continue };
            let mnode = NodePath::new(&["materials", &mat.name]);
            // the numbers once per material, however many physics use it
            if !seen.contains(&mat.name) {
                seen.push(mat.name.clone());
                if let Some(p) = pc.problem() {
                    let mut i = Issue::error(
                        mnode.clone(),
                        format!("phase change of \"{}\": {p}", mat.name),
                    );
                    i = if pc.liquidus < pc.solidus {
                        i.rule("material.phase_change_range")
                    } else if !(pc.latent_heat.is_finite() && pc.latent_heat > 0.0) {
                        i.rule("material.phase_change_latent_heat")
                    } else {
                        i.rule("material.phase_change_invalid")
                    };
                    i = match pc.repaired() {
                        Some(r) if pc.liquidus < pc.solidus => i.fix(
                            "Swap the solidus and liquidus",
                            "material.phase_change",
                            json!({"material": mat.name, "phase_change": r}),
                        ),
                        Some(r) => i.fix(
                            "Use the automatic values",
                            "material.phase_change",
                            json!({"material": mat.name, "phase_change": r}),
                        ),
                        None => i.fix(
                            "Switch the phase change off",
                            "material.phase_change",
                            json!({"material": mat.name, "phase_change": null}),
                        ),
                    };
                    v.push(i);
                }
                if mat.thermal.is_none() {
                    v.push(
                        Issue::error(mnode.clone(), format!("\"{}\" melts and solidifies, but has no heat properties: give it its specific heat, conductivity and thermal expansion", mat.name))
                            .rule("material.phase_change_thermal"),
                    );
                }
            }
            if c.free_surface() {
                v.push(
                    Issue::warning(node.clone(), format!("material \"{}\" melts and solidifies, but the free-surface (two-phase) solver's heat has no melting or solidification: it stays as it is", mat.name))
                        .rule("phase_change.free_surface")
                        .fix("Switch the phase change off", "material.phase_change", json!({"material": mat.name, "phase_change": null})),
                );
                continue;
            }
            if !c.equation_of_state.is_constant_density() {
                v.push(
                    Issue::error(node.clone(), format!("material \"{}\" melts and solidifies, which a physics with an ideal gas (a density that follows pressure and temperature) does not do", mat.name))
                        .rule("phase_change.constant_density")
                        .fix("Set the density constant", "physics.set", json!({"name": c.name, "equation_of_state": {"type": "constant_density"}})),
                );
            }
            if c.energy.is_none() {
                // start solid at the melting point, as a melting case does
                let mut e = crate::thermal::Energy::at(pc.solidus);
                e.buoyancy = c.gravity.is_some();
                v.push(
                    Issue::error(node.clone(), format!("material \"{}\" melts and solidifies, which needs the temperature: switch heat on", mat.name))
                        .rule("phase_change.needs_energy")
                        .fix("Switch heat on", "energy.set", json!({"physics": c.name, "energy": e}))
                        .hint("the fix starts the material solid at its melting point; for a solidification case set the initial temperature above the liquidus"),
                );
            }
            if c.time == Time::Steady {
                v.push(
                    Issue::error(node.clone(), format!("material \"{}\" melts and solidifies: the front moves in time, so the run must be transient", mat.name))
                        .rule("phase_change.needs_transient")
                        .fix("Make the run transient", "physics.set", json!({"name": c.name, "time": "transient"})),
                );
            }
        }
    }
    v
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::setup::{Material, SetupEdit};

    #[test]
    fn a_case_without_phase_change_still_reads_and_a_short_one_gets_the_defaults() {
        let m: Material =
            serde_json::from_str(r#"{"name": "Oil", "density": 900, "viscosity": 0.1}"#).unwrap();
        assert!(m.phase_change.is_none());
        let p: PhaseChange =
            serde_json::from_str(r#"{"solidus": 300, "liquidus": 305, "latent_heat": 2e5}"#)
                .unwrap();
        assert_eq!(p.mushy_constant(), AUTO_MUSHY_CONSTANT);
        assert!(p.mushy_constant.is_none() && p.solid_density.is_none());
        // round trip leaves the automatic values out
        let s = serde_json::to_string(&p).unwrap();
        assert!(!s.contains("mushy_constant"), "{s}");
        assert_eq!(serde_json::from_str::<PhaseChange>(&s).unwrap(), p);
    }

    #[test]
    fn the_liquid_fraction_is_linear_between_solidus_and_liquidus() {
        let p = PhaseChange::range(300.0, 310.0, 1e5);
        assert_eq!(p.liquid_fraction(290.0), 0.0);
        assert_eq!(p.liquid_fraction(300.0), 0.0);
        assert!((p.liquid_fraction(302.5) - 0.25).abs() < 1e-12);
        assert_eq!(p.liquid_fraction(310.0), 1.0);
        assert_eq!(p.liquid_fraction(400.0), 1.0);
        assert!(p.explain_range().contains("Voller & Prakash"));
    }

    #[test]
    fn a_pure_substance_gets_a_small_range_above_its_melting_point() {
        let p = PhaseChange::pure(302.78, 80_160.0);
        assert!(p.is_pure());
        assert_eq!(p.melting_range(), (302.78, 302.78 + AUTO_MELTING_RANGE));
        assert_eq!(p.melting_temperature(), 302.78);
        // solid at the melting point, liquid just above the range
        assert_eq!(p.liquid_fraction(302.78), 0.0);
        assert_eq!(p.liquid_fraction(302.80), 1.0);
        assert!(
            p.explain_range().contains("pure substance"),
            "{}",
            p.explain_range()
        );
        assert!(p.explain_mushy_constant().contains("Brent"));
    }

    #[test]
    fn the_sink_stops_the_solid_and_vanishes_in_the_liquid() {
        let p = PhaseChange::pure(273.15, 334_000.0);
        assert_eq!(p.sink(1.0), 0.0);
        assert!((p.sink(0.0) - AUTO_MUSHY_CONSTANT / CARMAN_KOZENY_EPSILON).abs() < 1e-3);
        assert!(p.sink(0.2) > p.sink(0.5) && p.sink(0.5) > p.sink(0.9));
        // the Stefan number of Gau & Viskanta's gallium experiment: wall 38 °C, melting point
        // 29.78 °C (Brent et al. 1988 quote Ste = 0.039)
        let ga = gallium().phase_change.unwrap();
        let ste = ga.stefan(381.5, 38.0 - 29.78);
        assert!((ste - 0.039).abs() < 5e-4, "{ste}");
    }

    #[test]
    fn wrong_numbers_are_caught() {
        assert!(PhaseChange::range(310.0, 300.0, 1e5)
            .problem()
            .unwrap()
            .contains("liquidus"));
        assert!(PhaseChange::pure(300.0, 0.0)
            .problem()
            .unwrap()
            .contains("latent heat"));
        assert!(PhaseChange::pure(-1.0, 1e5).problem().is_some());
        let mut p = PhaseChange::pure(300.0, 1e5);
        p.mushy_constant = Some(-5.0);
        assert!(p.problem().unwrap().contains("mushy"));
        assert_eq!(p.repaired().unwrap().mushy_constant, None);
        assert_eq!(
            PhaseChange::range(310.0, 300.0, 1e5)
                .repaired()
                .unwrap()
                .melting_range(),
            (300.0, 310.0)
        );
        assert!(PhaseChange::pure(300.0, 0.0).repaired().is_none());
    }

    fn setup_with(m: Material, steady: bool, energy: bool) -> Setup {
        let mut s = crate::setup::templates::wind_tunnel("p.stl".into(), 1.0, 0.1, m);
        let c = s.physics.get_mut(0).unwrap();
        c.time = if steady {
            Time::Steady
        } else {
            Time::Transient
        };
        c.energy = energy.then(|| crate::thermal::Energy::at(300.0));
        s
    }

    #[test]
    fn the_checks_ask_for_heat_and_a_transient_run_with_fixes() {
        let s = setup_with(gallium(), true, false);
        let v = issues(&s);
        let e = v
            .iter()
            .find(|i| i.rule == "phase_change.needs_energy")
            .expect("needs energy");
        assert_eq!(e.fix.as_ref().unwrap().command, "energy.set");
        let t = v
            .iter()
            .find(|i| i.rule == "phase_change.needs_transient")
            .expect("needs transient");
        assert_eq!(t.fix.as_ref().unwrap().params["time"], "transient");
        // with heat and a transient run there is nothing to say
        let s = setup_with(gallium(), false, true);
        assert!(issues(&s).is_empty(), "{:?}", issues(&s));
        // and the whole case check carries them
        let s = setup_with(gallium(), true, true);
        assert!(s
            .issues()
            .iter()
            .any(|i| i.rule == "phase_change.needs_transient"));
    }

    #[test]
    fn swapped_temperatures_get_a_swap_and_a_zero_latent_heat_is_an_error() {
        let mut m = gallium();
        m.phase_change = Some(PhaseChange::range(310.0, 300.0, 1e5));
        let v = issues(&setup_with(m.clone(), false, true));
        let i = v
            .iter()
            .find(|i| i.rule == "material.phase_change_range")
            .unwrap();
        assert_eq!(
            i.fix.as_ref().unwrap().params["phase_change"]["solidus"],
            300.0
        );
        m.phase_change = Some(PhaseChange::pure(300.0, 0.0));
        let v = issues(&setup_with(m, false, true));
        assert!(v
            .iter()
            .any(|i| i.rule == "material.phase_change_latent_heat"
                && i.fix.as_ref().unwrap().params["phase_change"].is_null()));
    }

    #[test]
    fn the_command_copies_a_built_in_material_and_rejects_wrong_numbers() {
        let mut s = setup_with(crate::setup::material("Water").unwrap(), false, true);
        let pc = PhaseChange::pure(273.15, 334_000.0);
        let node = s
            .apply(SetupEdit::SetPhaseChange {
                material: "water".into(),
                phase_change: Some(pc),
            })
            .unwrap();
        assert_eq!(node.node.0, "materials/Water");
        assert_eq!(s.material("Water").unwrap().phase_change, Some(pc));
        assert_eq!(
            SetupEdit::SetPhaseChange {
                material: "Water".into(),
                phase_change: None
            }
            .id(),
            "material.phase_change"
        );
        assert!(s
            .apply(SetupEdit::SetPhaseChange {
                material: "Water".into(),
                phase_change: Some(PhaseChange::pure(273.15, -1.0))
            })
            .is_err());
        assert!(s
            .apply(SetupEdit::SetPhaseChange {
                material: "Honey".into(),
                phase_change: None
            })
            .unwrap_err()
            .contains("material.add"));
        s.apply(SetupEdit::SetPhaseChange {
            material: "Water".into(),
            phase_change: None,
        })
        .unwrap();
        assert_eq!(s.material("Water").unwrap().phase_change, None);
    }
}
