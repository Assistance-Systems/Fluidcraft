// SPDX-License-Identifier: AGPL-3.0-or-later
//! What the advisor needs about the Eulerian multiphase model of a physics: what the dispersed
//! phase is, one bubble's or particle's terminal velocity, Eötvös number and relaxation time,
//! the bubble size at which the lift turns over, the flow's speed and size for the Stokes
//! number, the volume fractions set, the walls the continuous phase sticks to and the cells'
//! size.

use fluidcraft::case::{Case, MeshKind, PolySource, SolverMethod};
use fluidcraft_advisor::{EulerianFacts, SingleParticle};
use fluidcraft_case::eulerian::{PairKind, PhaseBc};
use fluidcraft_case::mixture::Dispersed;
use fluidcraft_case::setup::{BoundaryKind, Continuum, Turbulence};

/// The Eulerian model of physics `p` of `case` (None without one); `part` is the part's size
/// (m), the flow's length scale.
pub(super) fn eulerian_facts(case: &Case, p: &Continuum, part: Option<[f64; 3]>) -> Option<EulerianFacts> {
    let e = p.eulerian.as_ref()?;
    let phase = e.phases.first()?;
    let setup = &case.setup;
    let pair = phase.pair(setup, p).ok();
    let single = pair.filter(|s| s.gravity > 0.0).map(|s| {
        let terminal = s.terminal();
        SingleParticle { terminal, reynolds: s.reynolds(terminal), eotvos: if s.fluid { s.eotvos() } else { 0.0 }, relaxation_time: s.relaxation_time() }
    });
    let what = match phase.material {
        Dispersed::Bubbles { .. } => "bubbles",
        Dispersed::Material { .. } => "drops",
        Dispersed::Particles { .. } => "particles",
    };
    let kind = pair.map(|s| s.kind);
    let regions: Vec<&fluidcraft_case::setup::Region> = setup.regions.iter().filter(|r| r.physics == p.name).collect();
    let boundaries = || regions.iter().flat_map(|r| r.boundaries.iter());
    // the flow's speed: the fastest inlet, or the bubbles' own rise when that is faster
    let inlet = boundaries()
        .filter_map(|b| match b.kind {
            BoundaryKind::Inlet { speed, .. } => Some(speed.abs()),
            _ => None,
        })
        .fold(0.0, f64::max);
    let speed = inlet.max(single.map_or(0.0, |s| s.terminal));
    let length = part.map(|s| s[0].max(s[1]).max(s[2])).filter(|l| l.is_finite() && *l > 0.0);
    let flow = length.filter(|_| speed > 0.0 && speed.is_finite()).map(|l| (speed, l));
    let mut fractions = vec![];
    if phase.initial > 0.0 {
        fractions.push(("the starting value".to_string(), phase.initial));
    }
    for (k, s) in phase.start.iter().enumerate() {
        fractions.push((format!("start region {}", k + 1), s.fraction));
    }
    for b in boundaries() {
        if let Some(i) = b.eulerian.as_ref().and_then(|bc| bc.inflow(&phase.name)) {
            fractions.push((format!("inlet \"{}\"", b.name), i.fraction));
        }
    }
    let no_slip_walls = boundaries().any(|b| matches!(b.kind, BoundaryKind::Wall { slip: false }) && !matches!(b.eulerian, Some(PhaseBc::Degassing)));
    // an automated mesh of one size: its base size
    let cell = match case.active_mesh().map(|m| &m.kind) {
        Some(MeshKind::Polyhedral { source: PolySource::Automated { base_size, zones, .. } }) if *base_size > 0.0 && zones.is_empty() => Some(*base_size),
        _ => None,
    };
    let ignored_by = match case.solver.method {
        SolverMethod::Lbm { .. } => Some("the lattice Boltzmann solver".to_string()),
        SolverMethod::FvDensity { .. } => Some("the density-based solver".to_string()),
        SolverMethod::FvRans { .. } => None,
    };
    Some(EulerianFacts {
        physics: p.name.clone(),
        model: e.clone(),
        what: what.into(),
        bubbles: kind.map_or(what == "bubbles", |k| k == PairKind::BubblesInLiquid),
        in_gas: matches!(kind, Some(PairKind::DropsInGas | PairKind::ParticlesInGas | PairKind::GasInGas)),
        turbulent: p.turbulence != Turbulence::Laminar,
        single,
        lift_reversal: pair.and_then(|s| s.lift_reversal_diameter()),
        flow,
        fractions,
        no_slip_walls,
        cell,
        ignored_by,
        head: pair.filter(|s| s.gravity > 0.0).and_then(|s| length.map(|l| s.rho_c * s.gravity * l)),
        reference_pressure: p.reference_pressure.value,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use fluidcraft_case::eulerian::Eulerian;

    /// A water column with a sparger in its floor and a degassing top: the case as the advisor
    /// sees it.
    fn column() -> Case {
        let setup = serde_json::from_value(serde_json::json!({
            "physics": [{"name": "Water", "phases": {"type": "single", "material": "Water"}, "time": "transient", "turbulence": "k_omega_sst",
                         "gravity": [0.0, -9.80665, 0.0], "initial": {"type": "uniform", "velocity": [0.0, 0.0, 0.0]},
                         "eulerian": Eulerian::air_bubbles()}],
            "regions": [{"name": "Column", "physics": "Water",
                         "domain": {"upstream": 1.0, "downstream": 1.0, "sides": 1.0, "above": 1.0, "below": 1.0},
                         "boundaries": [{"name": "Walls", "surfaces": ["left", "right"], "type": "wall"},
                                        {"name": "Sparger", "surfaces": ["bottom"], "type": "inlet", "speed": 0.0, "direction": [0.0, 1.0, 0.0],
                                         "eulerian": PhaseBc::gas_inlet("Air", [0.0, 0.1, 0.0])},
                                        {"name": "Top", "surfaces": ["top"], "type": "wall", "slip": true, "eulerian": {"type": "degassing"}}]}]
        }))
        .unwrap();
        let mut case = Case { setup, ..Default::default() };
        case.solver.method = SolverMethod::FvRans { time: fluidcraft::case::TimeScheme::Transient, turbulence: fluidcraft::case::RansModel::KOmegaSst };
        case
    }

    #[test]
    fn a_bubble_column_becomes_facts() {
        let case = column();
        let p = case.setup.physics.by_name("Water").unwrap();
        let f = eulerian_facts(&case, p, Some([0.2, 1.0, 0.05])).unwrap();
        assert!(f.bubbles && !f.in_gas && f.turbulent && f.no_slip_walls && f.ignored_by.is_none(), "{f:?}");
        assert_eq!(f.what, "bubbles");
        let one = f.single.unwrap();
        // 3 mm air bubbles in tap water rise at about 0.2 to 0.25 m/s (Tomiyama et al. 1998) and are not round
        assert!((0.18..0.27).contains(&one.terminal) && one.eotvos > 1.0 && one.relaxation_time > 0.0, "{one:?}");
        // the lift turns over at about 5.8 mm
        let dr = f.lift_reversal.unwrap();
        assert!((5.3e-3..6.3e-3).contains(&dr), "{dr}");
        assert_eq!(f.fractions, vec![("inlet \"Sparger\"".to_string(), 1.0)]);
        assert_eq!(f.flow, Some((one.terminal, 1.0)));
        // the advisor speaks: a gas inlet of fraction 1 is beyond bubbly flow
        let facts = fluidcraft_advisor::Facts { solver: fluidcraft_advisor::SolverKind::Fv, eulerian: Some(f), ..Default::default() };
        let rules: Vec<String> = fluidcraft_advisor::advise(&facts).into_iter().map(|i| i.rule).collect();
        assert!(rules.contains(&"bp.eulerian.fraction_range".to_string()), "{rules:?}");
        // on the lattice Boltzmann solver the model is not carried
        let mut lbm = case.clone();
        lbm.solver.method = Case::default().solver.method;
        let p = lbm.setup.physics.by_name("Water").unwrap();
        assert_eq!(eulerian_facts(&lbm, p, None).unwrap().ignored_by.as_deref(), Some("the lattice Boltzmann solver"));
        // no model, no facts
        let mut plain = case.clone();
        plain.setup.physics.get_mut(0).unwrap().eulerian = None;
        assert!(eulerian_facts(&plain, plain.setup.physics.get(0).unwrap(), None).is_none());
    }
}
