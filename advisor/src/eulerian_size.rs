// SPDX-License-Identifier: AGPL-3.0-or-later
//! Advice on the second round of the Eulerian model: bubble sizes that change (population
//! balance), and gas that expands. Catalog entries are `bp.eulerian.single_size_bubbles`,
//! `bp.eulerian.gas_expansion` and `bp.eulerian.coarse_classes` in `rules.rs`.

use crate::Facts;
use fluidcraft_case::eulerian_pop::PopulationBalance;
use fluidcraft_case::units::In;
use fluidcraft_case::{Issue, NodePath};
use serde_json::json;

/// Gas fraction from which collisions between bubbles are frequent enough that one fixed bubble
/// size is a poor stand-in (a rule of thumb: a tenth).
pub const CROWDED_GAS_FRACTION: f64 = 0.1;
/// Hydrostatic pressure over the domain, as a share of the reference pressure, from which the
/// gas's expansion matters (a tenth: about 1 m of water).
pub const EXPANSION_SHARE: f64 = 0.1;
/// Largest volume ratio between neighbouring size classes that keeps the size distribution from
/// being smeared by the fixed-pivot scheme (a rule of thumb: 4; Kumar & Ramkrishna used 2).
pub const COARSEST_CLASS_RATIO: f64 = 4.0;

pub(crate) fn rules(f: &Facts, v: &mut Vec<Issue>) {
    let Some(e) = &f.eulerian else { return };
    if e.ignored_by.is_some() || !e.bubbles {
        return;
    }
    let Some(phase) = e.model.phases.first() else { return };
    let node = NodePath::new(&["physics", &e.physics, "eulerian"]);
    let top = e.fractions.iter().map(|(_, a)| *a).fold(0.0, f64::max);
    if e.model.population.is_none() && top >= CROWDED_GAS_FRACTION {
        v.push(
            Issue::info(
                node.clone(),
                format!(
                    "the gas fraction reaches {top} and the bubbles keep one diameter ({}): at this fraction bubbles meet often, coalesce and break up, so their size changes along the flow",
                    In((phase.diameter * 1e3 * 100.0).round() / 100.0, "mm")
                ),
            )
            .rule("bp.eulerian.single_size_bubbles")
            .fix("Let the bubble sizes change (population balance)", "eulerian.population", json!({"physics": e.physics, "population": PopulationBalance::default()})),
        );
    }
    if !e.model.gas_expansion {
        let p_ref = if e.reference_pressure > 0.0 { e.reference_pressure } else { 101_325.0 };
        if let Some(head) = e.head.filter(|h| *h >= EXPANSION_SHARE * p_ref) {
            v.push(
                Issue::info(
                    node.clone(),
                    format!("the liquid's weight over the domain is {:.0}, {:.0} % of the reference pressure: bubbles rising through it grow by about that much, which constant-density gas leaves out", In(head / 1e3, "kPa"), 100.0 * head / p_ref),
                )
                .rule("bp.eulerian.gas_expansion")
                .fix("Let the gas expand", "eulerian.expansion", json!({"physics": e.physics, "enabled": true})),
            );
        }
    }
    if let Some(pop) = &e.model.population {
        let d = pop.diameters(phase.diameter);
        if d.len() >= 2 {
            let ratio = (d[1] / d[0]).powi(3);
            if ratio > COARSEST_CLASS_RATIO {
                let mut more = pop.clone();
                // enough classes to bring the volume ratio under the limit over the same range
                let span = (d[d.len() - 1] / d[0]).powi(3);
                more.classes = ((span.ln() / COARSEST_CLASS_RATIO.ln()).ceil() as usize + 1).clamp(pop.classes, fluidcraft_case::eulerian_pop::CLASSES_RANGE.1);
                v.push(
                    Issue::warning(
                        node.clone(),
                        format!("the size classes grow by a factor of {:.1} in volume from one to the next: the discretisation smears the size distribution, and the predicted bubble size depends on the classes more than on break-up and coalescence", ratio),
                    )
                    .rule("bp.eulerian.coarse_classes")
                    .fix(format!("Use {} classes", more.classes), "eulerian.population", json!({"physics": e.physics, "population": more})),
                );
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{RULES, SingleParticle};
    use crate::EulerianFacts;
    use fluidcraft_case::eulerian::Eulerian;

    fn facts(model: Eulerian, fraction: f64, head: Option<f64>) -> Facts {
        let e = EulerianFacts {
            physics: "Water".into(),
            model,
            what: "bubbles".into(),
            bubbles: true,
            in_gas: false,
            turbulent: true,
            single: Some(SingleParticle { terminal: 0.23, reynolds: 690.0, eotvos: 1.2, relaxation_time: 0.02 }),
            lift_reversal: Some(5.8e-3),
            flow: Some((0.23, 1.0)),
            fractions: vec![("inlet".into(), fraction)],
            no_slip_walls: true,
            cell: None,
            ignored_by: None,
            head,
            reference_pressure: 0.0,
        };
        Facts { eulerian: Some(e), ..Default::default() }
    }

    fn found(f: &Facts) -> Vec<Issue> {
        let mut v = vec![];
        rules(f, &mut v);
        for i in &v {
            assert!(RULES.iter().any(|r| r.id == i.rule), "{} is not in the catalog", i.rule);
        }
        v
    }

    #[test]
    fn crowded_bubbles_and_deep_columns_get_advice_and_a_fix() {
        let v = found(&facts(Eulerian::air_bubbles(), 0.15, Some(0.3 * 101_325.0)));
        let ids: Vec<&str> = v.iter().map(|i| i.rule.as_str()).collect();
        assert!(ids.contains(&"bp.eulerian.single_size_bubbles") && ids.contains(&"bp.eulerian.gas_expansion"), "{ids:?}");
        assert!(v.iter().all(|i| i.fix.as_ref().is_some_and(|f| f.command.starts_with("eulerian."))));
        // dilute and shallow: quiet
        assert!(found(&facts(Eulerian::air_bubbles(), 0.02, Some(5_000.0))).is_empty());
        // both on: quiet
        let mut m = Eulerian::air_bubbles();
        m.population = Some(PopulationBalance::default());
        m.gas_expansion = true;
        assert!(found(&facts(m, 0.15, Some(0.3 * 101_325.0))).is_empty());
    }

    #[test]
    fn classes_too_far_apart_are_flagged_with_more_of_them() {
        let mut m = Eulerian::air_bubbles();
        m.population = Some(PopulationBalance { classes: 3, ..Default::default() });
        let v = found(&facts(m, 0.02, None));
        assert_eq!(v.len(), 1);
        assert_eq!(v[0].rule, "bp.eulerian.coarse_classes");
        let more: PopulationBalance = serde_json::from_value(v[0].fix.as_ref().unwrap().params["population"].clone()).unwrap();
        assert!(more.classes > 3);
        let d = more.diameters(m_diameter());
        assert!((d[1] / d[0]).powi(3) <= COARSEST_CLASS_RATIO * 1.0001);
    }

    fn m_diameter() -> f64 {
        Eulerian::air_bubbles().phases[0].diameter
    }
}
