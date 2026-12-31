// SPDX-License-Identifier: AGPL-3.0-or-later
//! Advice on reacting flow ([`fluidcraft_case::combustion`]): the rate model against the
//! turbulence (eddy dissipation needs turbulent mixing and cannot light or put out a flame; the
//! finite rate alone needs a resolved flame), the mesh across a laminar flame front, and the
//! radiation of a large flame. The catalog entries are in `rules.rs` (`bp.reactions.*`).

use crate::{Facts, SolverKind};
use fluidcraft_case::combustion::{has_k_epsilon, RateModel};
use fluidcraft_case::setup::Turbulence;
use fluidcraft_case::units::In;
use fluidcraft_case::{Issue, NodePath};
use serde::{Deserialize, Serialize};
use serde_json::json;

/// The reactions of the physics the flow is in, as the advisor sees them.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct ReactionFacts {
    /// Physics name (tree node `physics/<name>/species/reactions`).
    pub physics: String,
    /// The mechanism: a library id ("methane_1step") or "custom".
    pub mechanism: String,
    /// The rate model in use.
    pub rate: RateModel,
    /// The user picked the rate model (it is not the automatic choice).
    pub rate_chosen: bool,
    /// The physics' turbulence model.
    pub turbulence: Turbulence,
    /// Heat is on.
    pub energy: bool,
    /// The radiation model's id when radiation is on ("p1", "discrete_ordinates",
    /// "surface_to_surface").
    pub radiation: Option<String>,
    /// The finest cells of the mesh plan, m (an automated mesh with a known base size).
    pub finest_cell: Option<f64>,
    /// How large the space the flame burns in is: the part's largest extent, m.
    pub size: Option<f64>,
}

/// The thermal thickness of a laminar hydrocarbon–air flame at atmospheric pressure, m:
/// (T_b − T_u)/max |dT/dx|, about 0.5 mm near stoichiometric (Poinsot & Veynante 2005, ch. 2).
/// Hydrogen–air flames are thinner, about 0.3 mm.
pub const FLAME_THICKNESS: f64 = 5e-4;
pub const FLAME_THICKNESS_HYDROGEN: f64 = 3e-4;

/// Cells across a laminar flame front that resolve it.
pub const CELLS_ACROSS_FLAME: f64 = 10.0;

/// From this size on (m), a flame's radiation is a large share of its heat.
pub const RADIATING_SIZE: f64 = 1.0;

fn mm(x: f64) -> String {
    let v = x * 1e3;
    if v >= 10.0 {
        format!("{v:.0}", v = In(v, "mm"))
    } else if v >= 0.1 {
        format!("{v:.2}", v = In(v, "mm"))
    } else {
        format!("{v:.3}", v = In(v, "mm"))
    }
}

/// Every reacting-flow finding.
pub(crate) fn rules(f: &Facts, v: &mut Vec<Issue>) {
    let Some(r) = &f.reactions else { return };
    let node = NodePath::new(&["physics", &r.physics, "species", "reactions"]);
    if f.solver == SolverKind::Lbm {
        v.push(
            Issue::warning(node, "the lattice Boltzmann method ignores the reactions: it computes the flow of one fluid alone, without heat or gases")
                .rule("bp.reactions.ignored_by_lbm")
                .fix("Use the finite-volume method", "solver.set", json!({"method": {"method": "fv_rans", "time": "steady", "turbulence": "realizable_k_epsilon"}})),
        );
        return;
    }
    let laminar = matches!(r.turbulence, Turbulence::Laminar | Turbulence::Inviscid);
    let k_eps = has_k_epsilon(r.turbulence);
    // eddy dissipation is turbulent mixing: no turbulence, no rate
    if r.rate.uses_turbulence() && !k_eps {
        let flow = if laminar { "the flow is laminar".to_string() } else { format!("{} has no k and ε", r.turbulence.label()) };
        v.push(
            Issue::warning(
                node.clone(),
                format!("{} burns as fast as turbulent eddies mix fuel and air, but {flow}: in a laminar flame molecular diffusion and the kinetics set the rate", r.rate.label()),
            )
            .rule("bp.reactions.edm_needs_turbulence")
            .fix("Use the finite rate", "reactions.rate", json!({"physics": r.physics, "rate": "finite_rate"})),
        );
    }
    // eddy dissipation alone burns whatever mixes, however cold
    if r.rate == RateModel::EddyDissipation && k_eps {
        v.push(
            Issue::warning(
                node.clone(),
                "eddy dissipation alone burns wherever fuel, air and hot products mix, however cold the gas: it cannot light a flame, put one out or lift it off its burner",
            )
            .rule("bp.reactions.edm_ignition")
            .fix("Take the slower of the finite rate and eddy dissipation", "reactions.rate", json!({"physics": r.physics, "rate": "finite_rate_eddy_dissipation"})),
        );
    }
    // the finite rate at the mean state is not the mean rate of a turbulent flame
    if r.rate == RateModel::FiniteRate && r.turbulence.is_rans() {
        let issue = Issue::warning(
            node.clone(),
            format!(
                "the finite rate takes the Arrhenius rates at the mean temperature and composition, but {} averages the turbulent flame: its mean rate is not the rate at the mean state, and the flame front is far thinner than the cells",
                r.turbulence.label()
            ),
        )
        .rule("bp.reactions.finite_rate_turbulent");
        v.push(if k_eps {
            issue.fix("Take the slower of the finite rate and eddy dissipation", "reactions.rate", json!({"physics": r.physics, "rate": "finite_rate_eddy_dissipation"}))
        } else {
            issue.hint("Use a k-ε or k-ω model, whose k and ε give eddy dissipation its mixing rate, and the finite rate / eddy dissipation.")
        });
    }
    // a laminar flame front needs cells across it
    if r.rate == RateModel::FiniteRate && laminar {
        if let Some(dx) = r.finest_cell.filter(|d| *d > 0.0) {
            let thick = if r.mechanism.starts_with("hydrogen") { FLAME_THICKNESS_HYDROGEN } else { FLAME_THICKNESS };
            let need = thick / CELLS_ACROSS_FLAME;
            if dx > need {
                v.push(
                    Issue::warning(
                        node.clone(),
                        format!(
                            "a laminar flame front is about {} thick, and the finest cells are {}: {:.1} cells across it, where about {CELLS_ACROSS_FLAME:.0} resolve it; coarser cells thicken the flame and make its speed depend on the mesh. Refine where the flame burns to {} or less",
                            mm(thick),
                            mm(dx),
                            thick / dx,
                            mm(need)
                        ),
                    )
                    .rule("bp.reactions.flame_resolution"),
                );
            }
        }
    }
    // a large flame radiates a large share of its heat
    let carried = matches!(r.radiation.as_deref(), Some("p1") | Some("discrete_ordinates"));
    if let Some(size) = r.size.filter(|s| *s >= RADIATING_SIZE && r.energy && !carried) {
        let how = match r.radiation.as_deref() {
            Some(_) => "surface-to-surface radiation has no gas to carry it",
            None => "radiation is off",
        };
        let on = fluidcraft_case::radiation::Radiation::new(fluidcraft_case::radiation::RadiationModel::DiscreteOrdinates);
        v.push(
            Issue::warning(
                NodePath::new(&["physics", &r.physics, "energy"]),
                format!(
                    "the flame burns in a space {size:.1} across: flames this size give off 10 to 40 % of their heat as radiation (the sootier the more), but {how}, so that heat stays in the gas and the flame and its products run too hot",
                    size = In(size, "m")
                ),
            )
            .rule("bp.reactions.radiation")
            .fix("Switch radiation on (discrete ordinates)", "radiation.set", json!({"physics": r.physics, "radiation": on})),
        );
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{advise, RULES};

    fn flame(rate: RateModel, turbulence: Turbulence) -> Facts {
        Facts {
            solver: SolverKind::Fv,
            reactions: Some(ReactionFacts {
                physics: "Gas".into(),
                mechanism: "methane_1step".into(),
                rate,
                rate_chosen: true,
                turbulence,
                energy: true,
                radiation: Some("discrete_ordinates".into()),
                finest_cell: None,
                size: Some(0.5),
            }),
            ..Default::default()
        }
    }

    fn reaction_rules(f: &Facts) -> Vec<String> {
        advise(f).into_iter().map(|i| i.rule).filter(|r| r.starts_with("bp.reactions.")).collect()
    }

    #[test]
    fn well_set_flames_raise_nothing_and_every_rule_is_catalogued() {
        // a turbulent flame on the slower of the two rates, a laminar one on the finite rate
        assert!(reaction_rules(&flame(RateModel::FiniteRateEddyDissipation, Turbulence::RealizableKEpsilon)).is_empty());
        assert!(reaction_rules(&flame(RateModel::FiniteRate, Turbulence::Laminar)).is_empty());
        let mut all = vec![];
        for rate in RateModel::ALL {
            for t in [Turbulence::Laminar, Turbulence::KOmegaSst, Turbulence::SpalartAllmaras, Turbulence::Les] {
                let mut f = flame(rate, t);
                let r = f.reactions.as_mut().unwrap();
                (r.radiation, r.size, r.finest_cell) = (None, Some(3.0), Some(1e-3));
                all.extend(reaction_rules(&f));
            }
        }
        let mut f = flame(RateModel::FiniteRate, Turbulence::Laminar);
        f.solver = SolverKind::Lbm;
        all.extend(reaction_rules(&f));
        all.sort();
        all.dedup();
        assert_eq!(all.len(), 6, "{all:?}");
        for id in &all {
            assert!(RULES.iter().any(|r| r.id == id), "{id} is not in the catalog");
        }
    }

    #[test]
    fn eddy_dissipation_needs_k_and_epsilon_and_cannot_ignite() {
        assert_eq!(reaction_rules(&flame(RateModel::EddyDissipation, Turbulence::Laminar)), ["bp.reactions.edm_needs_turbulence"]);
        assert_eq!(reaction_rules(&flame(RateModel::FiniteRateEddyDissipation, Turbulence::SpalartAllmaras)), ["bp.reactions.edm_needs_turbulence"]);
        let issues = advise(&flame(RateModel::EddyDissipation, Turbulence::StandardKEpsilon));
        let i = issues.iter().find(|i| i.rule == "bp.reactions.edm_ignition").unwrap();
        assert_eq!(i.fix.as_ref().unwrap().params["rate"], "finite_rate_eddy_dissipation");
    }

    #[test]
    fn finite_rate_in_rans_and_the_laminar_flame_front() {
        assert_eq!(reaction_rules(&flame(RateModel::FiniteRate, Turbulence::KOmegaSst)), ["bp.reactions.finite_rate_turbulent"]);
        // LES resolves part of the flame: no advice
        assert!(reaction_rules(&flame(RateModel::FiniteRate, Turbulence::Les)).is_empty());
        let mut f = flame(RateModel::FiniteRate, Turbulence::Laminar);
        f.reactions.as_mut().unwrap().finest_cell = Some(2e-4);
        let issues = advise(&f);
        let i = issues.iter().find(|i| i.rule == "bp.reactions.flame_resolution").unwrap();
        assert!(i.message.contains("0.050 mm"), "{}", i.message);
        f.reactions.as_mut().unwrap().finest_cell = Some(4e-5);
        assert!(reaction_rules(&f).is_empty());
    }

    #[test]
    fn radiation_only_for_large_flames_without_a_gas_model() {
        let mut f = flame(RateModel::FiniteRateEddyDissipation, Turbulence::RealizableKEpsilon);
        f.reactions.as_mut().unwrap().radiation = None;
        assert!(reaction_rules(&f).is_empty(), "a small flame");
        f.reactions.as_mut().unwrap().size = Some(2.0);
        assert_eq!(reaction_rules(&f), ["bp.reactions.radiation"]);
        f.reactions.as_mut().unwrap().radiation = Some("p1".into());
        assert!(reaction_rules(&f).is_empty());
    }
}
