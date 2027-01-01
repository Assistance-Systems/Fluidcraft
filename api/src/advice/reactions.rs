// SPDX-License-Identifier: AGPL-3.0-or-later
//! What the advisor needs about the reactions of a physics: the mechanism and its rate model
//! against the turbulence, heat and radiation, the finest cells of the mesh plan (for the
//! laminar flame front) and the size of the space the flame burns in.

use fluidcraft::case::{Case, MeshKind, PolySource};
use fluidcraft_advisor::ReactionFacts;
use fluidcraft_case::setup::Continuum;

/// The reactions of physics `p` (None without them); `part` is the part's size (m), for the
/// automated mesh's automatic base size and the flame's surroundings.
pub(super) fn reaction_facts(case: &Case, p: Option<&Continuum>, part: Option<[f64; 3]>) -> Option<ReactionFacts> {
    let p = p?;
    let r = p.species.as_ref()?.reactions.as_ref()?;
    let largest = part.map(|s| s[0].max(s[1]).max(s[2])).filter(|l| l.is_finite() && *l > 0.0);
    // the finest cells an automated mesh makes: its base size, or its finest refinement zone
    let finest_cell = match case.active_mesh().map(|m| &m.kind) {
        Some(MeshKind::Polyhedral { source: PolySource::Automated { base_size, zones, controls, .. } }) => {
            let base = if *base_size > 0.0 { Some(*base_size) } else { largest.map(|l| controls.level.base_size(l)) };
            base.map(|b| zones.iter().map(|z| z.cell_size(b)).fold(b, f64::min))
        }
        _ => None,
    };
    Some(ReactionFacts {
        physics: p.name.clone(),
        mechanism: r.mechanism.clone(),
        rate: r.rate.value,
        rate_chosen: r.rate.locked,
        turbulence: p.turbulence,
        energy: p.energy.is_some(),
        radiation: p.energy.as_ref().and_then(|e| e.radiation.as_ref()).map(|m| m.model.id().to_string()),
        finest_cell,
        size: largest,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use fluidcraft_case::combustion::RateModel;
    use fluidcraft_case::setup::{SetupEdit, Turbulence};

    /// A box of methane, oxygen and nitrogen burning the library's one-step methane.
    fn burner(turbulence: &str) -> Case {
        let mut setup: fluidcraft_case::setup::Setup = serde_json::from_value(serde_json::json!({
            "physics": [{"name": "Gas", "phases": {"type": "single", "material": "Air"}, "time": "steady", "turbulence": turbulence,
                         "initial": {"type": "uniform", "velocity": [0.0, 0.0, 0.0]}, "density": {"type": "ideal_gas"},
                         "energy": {"initial_temperature": 300.0},
                         "species": {"carrier": "n2", "components": [{"gas": "ch4", "initial": 0.05}, {"gas": "o2", "initial": 0.2}]}}],
            "regions": [{"name": "Box", "physics": "Gas",
                         "domain": {"upstream": 1.0, "downstream": 1.0, "sides": 1.0, "above": 1.0, "below": 1.0},
                         "boundaries": [{"name": "Walls", "surfaces": ["left", "right", "bottom", "top"], "type": "wall"}]}]
        }))
        .unwrap();
        setup.resolve();
        setup.apply(SetupEdit::PresetReactions { physics: "Gas".into(), mechanism: "methane_1step".into(), rate: None }).unwrap();
        Case { setup, ..Default::default() }
    }

    #[test]
    fn a_burner_becomes_facts() {
        let case = burner("realizable_k_epsilon");
        let f = reaction_facts(&case, case.setup.physics.get(0), Some([2.0, 0.5, 0.5])).unwrap();
        assert_eq!((f.physics.as_str(), f.mechanism.as_str()), ("Gas", "methane_1step"));
        // the automatic rate with k and ε: the slower of the finite rate and eddy dissipation
        assert_eq!((f.rate, f.rate_chosen), (RateModel::FiniteRateEddyDissipation, false));
        assert_eq!(f.turbulence, Turbulence::RealizableKEpsilon);
        assert!(f.energy && f.radiation.is_none() && f.size == Some(2.0));
        // the lattice tunnel of a new case has no automated mesh plan
        assert!(f.finest_cell.is_none());
        // without reactions, no facts
        let mut plain = case.clone();
        plain.setup.physics.get_mut(0).unwrap().species.as_mut().unwrap().reactions = None;
        assert!(reaction_facts(&plain, plain.setup.physics.get(0), None).is_none());
        // a laminar burner gets the finite rate
        let case = burner("laminar");
        assert_eq!(reaction_facts(&case, case.setup.physics.get(0), None).unwrap().rate, RateModel::FiniteRate);
    }
}
