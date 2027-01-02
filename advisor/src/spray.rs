// SPDX-License-Identifier: AGPL-3.0-or-later
//! Wall erosion and liquid droplets of the particle model: enough impacts per wall face for an
//! erosion map, near-wall cells against the particle size, turbulent dispersion for erosion,
//! dense flows, breakup at large Weber numbers, and the time step against the droplets' breakup
//! and heating times.

use crate::Facts;
use fluidcraft_case::particles::{Injector, ParticleModel};
use fluidcraft_case::units::written;
use fluidcraft_case::{Issue, NodePath};
use serde::{Deserialize, Serialize};
use serde_json::json;

/// Impacts a wall face needs for its erosion rate to mean something (Parsi et al. 2014: tens to
/// hundreds of particle impacts per face).
pub const IMPACTS_PER_FACE: u32 = 10;
/// Critical Weber number of droplet breakup (Pilch and Erdman 1987).
pub const CRITICAL_WEBER: f64 = 12.0;

/// The erosion and droplet facts of the physics with the particle model.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct SprayFacts {
    /// Physics name (tree node `physics/<name>/particles`).
    pub physics: String,
    /// The particle model as set (for fixes).
    pub model: ParticleModel,
    /// The flow is turbulent (a RANS model).
    pub turbulent: bool,
    /// The setup's injectors (for fixes that change one).
    pub injectors: Vec<Injector>,
    /// Largest particle diameter of the injectors, m.
    pub largest_diameter: f64,
    /// Mean particle volume fraction, when known.
    pub volume_fraction: Option<f64>,
    /// The time step of a transient flow, s.
    pub time_step: Option<f64>,
    /// The energy equation is on.
    pub energy: bool,
    /// What the latest run of this setup gave for erosion.
    #[serde(default)]
    pub erosion_run: Option<ErosionRunFacts>,
    /// The injectors whose particles are droplets.
    #[serde(default)]
    pub droplets: Vec<DropletFacts>,
}

/// The erosion map of the latest run.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct ErosionRunFacts {
    /// Fewest impacts on a face that was hit.
    pub fewest_impacts: u32,
    /// Share of the hit faces with fewer than [`IMPACTS_PER_FACE`] impacts.
    pub sparse_share: f64,
    /// Smallest height of the cells next to the eroding walls, m (0: not known).
    pub min_wall_cell: f64,
}

/// One injector of droplets.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct DropletFacts {
    pub injector: String,
    /// Weber number of its largest droplets at their slip speed, ρ_g U² d / σ.
    pub weber: f64,
    /// Their total breakup time (Pilch and Erdman 1987), s (infinite below the critical Weber number).
    pub breakup_time: f64,
    /// Their heating time ρ_l c_l d² / (6 k_g Nu), s.
    pub heating_time: f64,
    /// Their lifetime by the d² law, ρ_l d² / (4 ρ_g D Sh ln(1 + B_M)), s (0: not known or not
    /// evaporating).
    #[serde(default)]
    pub evaporation_time: f64,
}

/// Total breakup time of a droplet, in units of d/U √(ρ_l/ρ_g), against its Weber number
/// (Pilch and Erdman 1987, Int. J. Multiphase Flow 13, 741–757: their piecewise correlation of
/// the total breakup time); None below 12.
pub fn breakup_time_scale(we: f64) -> Option<f64> {
    let x = we - CRITICAL_WEBER;
    Some(match we {
        w if w < CRITICAL_WEBER => return None,
        w if w < 18.0 => 6.0 * x.max(1e-12).powf(-0.25),
        w if w < 45.0 => 2.45 * x.powf(0.25),
        w if w < 351.0 => 14.1 * x.powf(-0.25),
        w if w < 2670.0 => 0.766 * x.powf(0.25),
        _ => 5.5,
    })
}

fn sci(x: f64) -> String {
    let e = x.abs().log10().floor();
    if (-2.0..4.0).contains(&e) {
        format!("{x:.3}")
    } else {
        format!("{x:.1e}")
    }
}

/// The rules on erosion and droplets.
pub(crate) fn rules(f: &Facts, v: &mut Vec<Issue>) {
    let Some(s) = &f.spray else { return };
    let node = NodePath::new(&["physics", &s.physics, "particles"]);
    let set = |change: &dyn Fn(&mut ParticleModel)| {
        let mut m = s.model.clone();
        change(&mut m);
        json!({"physics": s.physics, "particles": m})
    };
    if s.model.erosion.is_some() {
        if let Some(r) = &s.erosion_run {
            if r.fewest_impacts < IMPACTS_PER_FACE && r.sparse_share > 0.5 {
                let mut i = Issue::warning(
                    node.clone(),
                    format!(
                        "in the last run {:.0} % of the wall faces hit had fewer than {IMPACTS_PER_FACE} particle impacts: their erosion rates are noise; track ten times as many parcels",
                        100.0 * r.sparse_share
                    ),
                )
                .rule("bp.erosion.impacts_per_face");
                if let Some(inj) = s.injectors.first() {
                    let more = Injector { parcels: (inj.parcels.saturating_mul(10)).min(1_000_000), ..inj.clone() };
                    i = i.fix(format!("Release {} parcels from \"{}\"", more.parcels, inj.name), "injector.set", json!({"injector": more}));
                }
                v.push(i);
            }
            if r.min_wall_cell > 0.0 && s.largest_diameter > r.min_wall_cell {
                v.push(
                    Issue::warning(
                        node.clone(),
                        format!(
                            "particles up to {} across meet wall cells only {} high: they hit the wall with the flow of cells smaller than they are, and the impact speeds and angles near the wall are less reliable; make the first cells at least a particle diameter high",
                            written(s.largest_diameter, "m", sci),
                            written(r.min_wall_cell, "m", sci)
                        ),
                    )
                    .rule("bp.erosion.near_wall_cells"),
                );
            }
        }
        if s.turbulent && !s.model.dispersion {
            v.push(
                Issue::warning(
                    node.clone(),
                    "erosion with the turbulent dispersion off: small particles then follow the mean flow and miss the walls that turbulence throws them at (bends, tees)",
                )
                .rule("bp.erosion.dispersion")
                .fix("Switch the random walk on", "particles.set", set(&|m| m.dispersion = true)),
            );
        }
        if s.volume_fraction.is_some_and(|phi| phi > 1e-3) {
            v.push(
                Issue::info(
                    node.clone(),
                    "a dense particle flow: particles shield the wall from each other and collide, which the tracking leaves out, so the erosion is overestimated",
                )
                .rule("bp.erosion.loading"),
            );
        }
    }
    for d in &s.droplets {
        if s.model.breakup.is_none() && d.weber > CRITICAL_WEBER {
            v.push(
                Issue::warning(
                    node.clone(),
                    format!("injector \"{}\"'s droplets meet the gas at a Weber number of about {:.0}, above 12: they break up, but breakup is off", d.injector, d.weber),
                )
                .rule("bp.droplets.breakup")
                .fix("Switch TAB breakup on", "particles.set", set(&|m| m.breakup = Some(Default::default()))),
            );
        }
        if let (Some(dt), true) = (s.time_step, s.model.breakup.is_some()) {
            if d.breakup_time.is_finite() && dt > d.breakup_time && s.model.coupling == fluidcraft_case::particles::Coupling::TwoWay {
                v.push(
                    Issue::warning(
                        node.clone(),
                        format!(
                            "the time step ({} s) is longer than injector \"{}\"'s droplets take to break up ({} s): the flow feels their breakup only a step later; take a shorter step",
                            sci(dt),
                            d.injector,
                            sci(d.breakup_time)
                        ),
                    )
                    .rule("bp.droplets.breakup_time_step"),
                );
            }
        }
        let exchange = s.energy || s.model.evaporation.as_ref().is_some_and(|e| !e.vapour_scalar.is_empty());
        if let (Some(dt), Some(_), true) = (s.time_step, &s.model.evaporation, exchange) {
            // the shorter of the heating time and the lifetime
            let (what, time) = match Some(d.evaporation_time).filter(|t| t.is_finite() && *t > 0.0) {
                Some(t) if t < d.heating_time => ("evaporate", t),
                _ => ("heat up", d.heating_time),
            };
            if dt > time {
                v.push(
                    Issue::warning(
                        node.clone(),
                        format!(
                            "the time step ({} s) is longer than injector \"{}\"'s droplets take to {what} ({} s): the heat and vapour they exchange reach the gas a step late and can overshoot; take a shorter step",
                            sci(dt),
                            d.injector,
                            sci(time)
                        ),
                    )
                    .rule("bp.droplets.exchange_time_step"),
                );
            }
        }
    }
    if let Some(e) = s.model.evaporation.as_ref().filter(|_| !s.droplets.is_empty()) {
        if !s.energy && e.gas_temperature <= 0.0 {
            v.push(
                Issue::warning(
                    node.clone(),
                    "the droplets evaporate into gas at 20 °C (the automatic value), as the energy equation is off: give the gas temperature and humidity of your case, or switch the energy equation on",
                )
                .rule("bp.evaporation.gas")
                .fix("Set the gas to 20 °C, dry, explicitly", "particles.set", set(&|m| {
                    if let Some(ev) = m.evaporation.as_mut() {
                        ev.gas_temperature = 293.15;
                    }
                })),
            );
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use fluidcraft_case::droplets::{Breakup, Evaporation};
    use fluidcraft_case::erosion::Erosion;

    fn facts(s: SprayFacts) -> Facts {
        Facts { spray: Some(s), ..Default::default() }
    }

    fn ids(f: &Facts) -> Vec<String> {
        let mut v = vec![];
        rules(f, &mut v);
        for i in &v {
            assert!(crate::RULES.iter().any(|r| r.id == i.rule), "{} is not in the catalog", i.rule);
        }
        v.iter().map(|i| i.rule.clone()).collect()
    }

    #[test]
    fn erosion_rules() {
        let model = ParticleModel { erosion: Some(Erosion::default()), dispersion: false, ..Default::default() };
        let base = SprayFacts {
            physics: "Air".into(),
            model,
            turbulent: true,
            injectors: vec![Injector::point("Sand", [0.0; 3], 2e-4, 2650.0)],
            largest_diameter: 2e-4,
            ..Default::default()
        };
        assert_eq!(ids(&facts(base.clone())), ["bp.erosion.dispersion"]);
        let run = ErosionRunFacts { fewest_impacts: 1, sparse_share: 0.8, min_wall_cell: 1e-4 };
        let f = facts(SprayFacts { erosion_run: Some(run), turbulent: false, volume_fraction: Some(0.01), ..base.clone() });
        assert_eq!(ids(&f), ["bp.erosion.impacts_per_face", "bp.erosion.near_wall_cells", "bp.erosion.loading"]);
        let good = ErosionRunFacts { fewest_impacts: 40, sparse_share: 0.0, min_wall_cell: 1e-3 };
        assert!(ids(&facts(SprayFacts { erosion_run: Some(good), turbulent: false, ..base })).is_empty());
    }

    #[test]
    fn droplet_rules() {
        let d = DropletFacts { injector: "Nozzle".into(), weber: 40.0, breakup_time: 1e-4, heating_time: 1e-3, evaporation_time: 0.0 };
        let base = SprayFacts { physics: "Air".into(), droplets: vec![d], ..Default::default() };
        assert_eq!(ids(&facts(base.clone())), ["bp.droplets.breakup"]);
        let model = ParticleModel {
            breakup: Some(Breakup::default()),
            evaporation: Some(Evaporation::default()),
            coupling: fluidcraft_case::particles::Coupling::TwoWay,
            ..Default::default()
        };
        let f = facts(SprayFacts { model: model.clone(), time_step: Some(1e-2), energy: true, ..base.clone() });
        assert_eq!(ids(&f), ["bp.droplets.breakup_time_step", "bp.droplets.exchange_time_step"]);
        // a step between the heating time and the lifetime is fine; one beyond a short lifetime is not
        let slow = DropletFacts { evaporation_time: 1.0, ..base.droplets[0].clone() };
        assert!(!ids(&facts(SprayFacts { model: model.clone(), time_step: Some(1e-4), energy: true, droplets: vec![slow], ..base.clone() }))
            .contains(&"bp.droplets.exchange_time_step".to_string()));
        let fast = DropletFacts { evaporation_time: 5e-5, ..base.droplets[0].clone() };
        let f = facts(SprayFacts { model, time_step: Some(1e-4), energy: true, droplets: vec![fast], ..base.clone() });
        let i = {
            let mut v = vec![];
            rules(&f, &mut v);
            v.into_iter().find(|i| i.rule == "bp.droplets.exchange_time_step").expect("the lifetime is shorter than the step")
        };
        assert!(i.message.contains("evaporate"), "{}", i.message);
        let model = ParticleModel { evaporation: Some(Evaporation::default()), ..Default::default() };
        let f = facts(SprayFacts { model, droplets: vec![DropletFacts { weber: 1.0, ..Default::default() }], ..base });
        assert_eq!(ids(&f), ["bp.evaporation.gas"]);
        // Pilch and Erdman: about 5 to 6 units of d/U √(ρ_l/ρ_g) at moderate Weber numbers
        assert!(breakup_time_scale(10.0).is_none());
        assert!((breakup_time_scale(100.0).unwrap() - 14.1 * 88f64.powf(-0.25)).abs() < 1e-12);
        assert_eq!(breakup_time_scale(5000.0), Some(5.5));
    }
}
