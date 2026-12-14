// SPDX-License-Identifier: AGPL-3.0-or-later
//! What the advisor needs about the mixture model of a physics: one bubble's or particle's
//! terminal velocity, Reynolds and Eötvös numbers and relaxation time, the flow's speed and size
//! for the Stokes number, the volume fractions set, and how the dispersed phase comes in and
//! leaves.

use fluidcraft::case::{Case, SolverMethod};
use fluidcraft_advisor::{MixtureFacts, SingleParticle};
use fluidcraft_case::mixture::DispersedBc;
use fluidcraft_case::setup::{BoundaryKind, Continuum, Time};

/// The mixture model of physics `p` of `case` (None without one); `part` is the part's size
/// (m), the flow's length scale.
pub(super) fn mixture_facts(case: &Case, p: &Continuum, part: Option<[f64; 3]>) -> Option<MixtureFacts> {
    let m = p.mixture.as_ref()?;
    let setup = &case.setup;
    let slip = m.slip(setup, p).ok();
    let single = slip.filter(|s| s.gravity > 0.0).map(|s| SingleParticle {
        terminal: s.terminal(s.gravity),
        reynolds: s.reynolds(s.gravity),
        eotvos: if s.fluid && s.surface_tension > 0.0 { s.eotvos(s.gravity) } else { 0.0 },
        relaxation_time: s.relaxation_time(),
    });
    let regions: Vec<&fluidcraft_case::setup::Region> = setup.regions.iter().filter(|r| r.physics == p.name).collect();
    let boundaries = || regions.iter().flat_map(|r| r.boundaries.iter().map(move |b| (*r, b)));
    // the flow's speed: the fastest inlet, or the bubbles' own rise when that is faster
    let inlet = boundaries()
        .filter_map(|(_, b)| match b.kind {
            BoundaryKind::Inlet { speed, .. } => Some(speed.abs()),
            _ => None,
        })
        .fold(0.0, f64::max);
    let speed = inlet.max(single.map_or(0.0, |s| s.terminal));
    let length = part.map(|s| s[0].max(s[1]).max(s[2])).filter(|l| l.is_finite() && *l > 0.0);
    let flow = length.filter(|_| speed > 0.0 && speed.is_finite()).map(|l| (speed, l));
    let mut fractions = vec![];
    if m.initial > 0.0 {
        fractions.push(("the starting value".to_string(), m.initial));
    }
    for (k, s) in m.start.iter().enumerate() {
        fractions.push((format!("start region {}", k + 1), s.fraction));
    }
    let mut fed = !m.injections.is_empty();
    let mut exits = vec![];
    let mut surface = None;
    for (r, b) in boundaries() {
        match (&b.kind, b.dispersed) {
            (BoundaryKind::Inlet { .. }, Some(DispersedBc::Fraction { value })) => {
                fractions.push((format!("inlet \"{}\"", b.name), value));
                fed |= value > 0.0;
            }
            // an inlet without a fraction of its own brings the starting one
            (BoundaryKind::Inlet { .. }, None) => fed |= m.initial > 0.0,
            (BoundaryKind::Outlet { .. }, _) | (_, Some(DispersedBc::Degassing)) => exits.push(b.name.clone()),
            (BoundaryKind::Wall { .. } | BoundaryKind::Symmetry, None) if surface.is_none() => {
                // a water surface by its name, not the surface of a part or body in the flow
                let n = b.name.to_lowercase();
                let named = ["surface", "top", "free", "lid"].iter().any(|w| n.contains(w));
                if named && !["part", "body", "hull"].iter().any(|w| n.contains(w)) {
                    surface = Some((r.name.clone(), b.name.clone()));
                }
            }
            _ => {}
        }
    }
    let ignored_by = match case.solver.method {
        SolverMethod::Lbm { .. } => Some("the lattice Boltzmann solver".to_string()),
        SolverMethod::FvDensity { .. } => Some("the density-based solver".to_string()),
        SolverMethod::FvRans { .. } => None,
    };
    Some(MixtureFacts {
        physics: p.name.clone(),
        mixture: m.clone(),
        rises: slip.is_some_and(|s| s.rho_d < s.rho_c),
        g: p.gravity.map(|g| (g[0] * g[0] + g[1] * g[1] + g[2] * g[2]).sqrt()).filter(|g| *g > 0.0),
        transient: p.time == Time::Transient,
        single,
        flow,
        fractions,
        fed,
        exits,
        surface,
        ignored_by,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A tank of water with an aerator in its floor: the case as the advisor sees it.
    fn aerated_tank(time: &str, surface: serde_json::Value) -> Case {
        let setup = serde_json::from_value(serde_json::json!({
            "physics": [{"name": "Water", "phases": {"type": "single", "material": "Water"}, "time": time, "turbulence": "laminar",
                         "gravity": [0.0, -9.80665, 0.0], "initial": {"type": "uniform", "velocity": [0.0, 0.0, 0.0]},
                         "mixture": {"dispersed": {"type": "bubbles", "gas": "air"}, "diameter": 3e-3, "drag": {"type": "ishii_zuber"},
                                     "start": [{"region": {"type": "box", "min": [0.0, 0.0, 0.0], "max": [1.0, 0.1, 1.0]}, "fraction": 0.05}],
                                     "injections": [{"name": "Aerator", "place": {"type": "zone", "shape": {"type": "box", "min": [0.4, 0.0, 0.4], "max": [0.6, 0.02, 0.6]}},
                                                     "rate": {"volume_flow": 1e-4}}]}}],
            "regions": [{"name": "Tank", "physics": "Water",
                         "domain": {"upstream": 1.0, "downstream": 1.0, "sides": 1.0, "above": 1.0, "below": 1.0},
                         "boundaries": [{"name": "Walls", "surfaces": ["left", "right", "bottom"], "type": "wall"}, surface]}]
        }))
        .unwrap();
        Case { setup, ..Default::default() }
    }

    #[test]
    fn an_aerated_tank_becomes_facts() {
        let surface = serde_json::json!({"name": "Water surface", "surfaces": ["top"], "type": "wall", "slip": true});
        let case = aerated_tank("steady", surface.clone());
        let p = case.setup.physics.by_name("Water").unwrap();
        let f = mixture_facts(&case, p, Some([2.0, 1.0, 0.5])).unwrap();
        assert!(f.rises && f.fed && f.exits.is_empty() && !f.transient);
        assert_eq!(f.surface, Some(("Tank".to_string(), "Water surface".to_string())));
        assert!(f.g.is_some_and(|g| (g - 9.80665).abs() < 1e-12));
        let one = f.single.unwrap();
        // distorted bubbles of 3 mm rise at about 0.23 m/s; air in water has a surface tension
        assert!((0.2..0.26).contains(&one.terminal) && one.eotvos > 1.0 && one.relaxation_time > 0.0, "{one:?}");
        // still water: the bubbles' own rise and the part's largest size set the Stokes number
        let (speed, length) = f.flow.unwrap();
        assert!((speed - one.terminal).abs() < 1e-12 && (length - 2.0).abs() < 1e-12);
        assert_eq!(f.fractions, vec![("start region 1".to_string(), 0.05)]);
        // a new case runs the lattice Boltzmann tunnel, which has no mixture model
        assert_eq!(f.ignored_by.as_deref(), Some("the lattice Boltzmann solver"));
        let mut fv = aerated_tank("transient", surface);
        fv.solver.method = SolverMethod::FvRans { time: fluidcraft::case::TimeScheme::Steady, turbulence: fluidcraft::case::RansModel::KOmegaSst };
        let p = fv.setup.physics.by_name("Water").unwrap();
        let f = mixture_facts(&fv, p, None).unwrap();
        assert!(f.ignored_by.is_none() && f.transient && f.flow.is_none());
        // a degassing surface is the way out
        let degassing = serde_json::json!({"name": "Top", "surfaces": ["top"], "type": "wall", "slip": true, "dispersed": {"type": "degassing"}});
        let case = aerated_tank("transient", degassing);
        let p = case.setup.physics.by_name("Water").unwrap();
        let f = mixture_facts(&case, p, None).unwrap();
        assert_eq!(f.exits, vec!["Top".to_string()]);
        assert!(f.surface.is_none());
        // a part's surface is no water surface
        let part = serde_json::json!({"name": "Part surface", "surfaces": ["top"], "type": "wall"});
        let case = aerated_tank("transient", part);
        let p = case.setup.physics.by_name("Water").unwrap();
        assert!(mixture_facts(&case, p, None).unwrap().surface.is_none());
        // an inlet with no fraction of its own brings the starting one
        let inlet = serde_json::json!({"name": "In", "surfaces": ["top"], "type": "inlet", "speed": 0.1, "direction": [0.0, -1.0, 0.0]});
        let mut fed = aerated_tank("transient", inlet);
        let m = fed.setup.physics.get_mut(0).unwrap().mixture.as_mut().unwrap();
        m.injections.clear();
        m.initial = 0.05;
        assert!(mixture_facts(&fed, fed.setup.physics.get(0).unwrap(), None).unwrap().fed);
        fed.setup.physics.get_mut(0).unwrap().mixture.as_mut().unwrap().initial = 0.0;
        assert!(!mixture_facts(&fed, fed.setup.physics.get(0).unwrap(), None).unwrap().fed);
        // no mixture, no facts
        let mut plain = case.clone();
        plain.setup.physics.get_mut(0).unwrap().mixture = None;
        assert!(mixture_facts(&plain, plain.setup.physics.get(0).unwrap(), None).is_none());
    }
}
