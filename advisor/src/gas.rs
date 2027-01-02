// SPDX-License-Identifier: AGPL-3.0-or-later
//! Advice for the ideal gas of the pressure-based solver (the finite-volume RANS solver with
//! "Density: ideal gas"), from the setup alone.
//!
//! The pressure-based solver lets a gas compress from Mach 0 to about 0.8: the density follows the
//! absolute pressure and the temperature, and the energy equation carries the pressure work and
//! the viscous heating. It solves the flow with the pressure as one equation and has no shock
//! capturing. So the one thing to say about its gas is where it ends:
//!
//! * `bp.physics.shock_waves` (the rule that speaks for a constant density too, here with the
//!   gas's own text): the free stream is at Mach 0.7 or more, where a body can get a pocket of
//!   supersonic flow and shock waves. The density-based solver captures them; the fix switches to it.
//!
//! Below Mach 0.7 there is nothing to say: the gas does what the flow needs. The rule for a
//! constant density in the Mach 0.3 to 0.7 band stays silent for a case that already has the gas
//! (`rules::compressibility`), and offers the gas as its fix for one that has not.

use crate::{Facts, SolverKind};
use fluidcraft_case::regime::SHOCKS_FROM_MACH;
use fluidcraft_case::setup::{BoundaryKind, Energy, Phases, Setup};
use fluidcraft_case::units::In;
use fluidcraft_case::{Issue, NodePath};
use serde::{Deserialize, Serialize};
use serde_json::json;

/// The ideal gas of the first region's physics, for the pressure-based solver.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct GasFacts {
    /// The physics (tree node `physics/<name>`).
    pub physics: String,
    /// The gas's starting temperature, K: the temperature its inlets bring unless they set one.
    pub temperature: f64,
    /// The fastest inlet's Mach number, from the gas's own speed of sound at that temperature;
    /// None while no inlet has a speed.
    pub mach: Option<f64>,
}

impl GasFacts {
    /// The facts of `setup`'s first region; None unless its physics is a single-fluid ideal gas
    /// whose properties are complete.
    pub fn of(setup: &Setup) -> Option<GasFacts> {
        let region = setup.regions.get(0)?;
        let p = setup.physics.by_name(&region.physics)?;
        if !matches!(p.phases, Phases::Single { .. }) {
            return None;
        }
        let gas = setup.gas(p)?.ok()?;
        let temperature = p.energy.as_ref().map_or(Energy::STANDARD_TEMPERATURE, |e| e.initial_temperature);
        if !(temperature.is_finite() && temperature > 0.0) {
            return None;
        }
        let fastest = region
            .boundaries
            .iter()
            .filter_map(|b| match b.kind {
                BoundaryKind::Inlet { speed, .. } => Some(speed.abs()),
                _ => None,
            })
            .fold(0.0, f64::max);
        let mach = (fastest > 0.0).then(|| fastest / gas.sound_speed(temperature));
        Some(GasFacts { physics: p.name.clone(), temperature, mach })
    }
}

pub(crate) fn rules(f: &Facts, v: &mut Vec<Issue>) {
    let (Some(g), Some(s)) = (&f.gas, &f.stream) else { return };
    // the density-based solver has a free stream of its own and its own rules
    if f.solver != SolverKind::Fv || s.mach.is_some() {
        return;
    }
    let Some(m) = g.mach.filter(|m| *m >= SHOCKS_FROM_MACH) else { return };
    v.push(
        Issue::warning(
            NodePath::new(&["physics", &g.physics]),
            format!(
                "the flow is at Mach {m:.2} ({:.0} in the gas at {:.0}): shock waves can form from about Mach {SHOCKS_FROM_MACH}, and the pressure-based solver does not capture them. Its ideal gas runs flow up to about Mach 0.8 where it stays free of shock waves (a duct, a flat plate, a slender body); where a body gets a pocket of supersonic flow the solver smears the pressure there or fails to settle",
                In(s.speed.abs(), "m/s"),
                In(g.temperature, "K")
            ),
        )
        .rule("bp.physics.shock_waves")
        .hint("The result is not the real flow at this speed: do not use its forces or pressures. For shock waves pick the solver \"Finite volume, density based\" (the fix does): it runs flow of an ideal gas, inviscid, laminar or turbulent (k-ω SST, wall-resolved). Below Mach 0.7 (about 240 m/s in air at 15 °C) the pressure-based gas holds.")
        .fix("Use the density-based solver", "solver.set", json!({"method": {"method": "fv_density", "flux": "hllc"}})),
    );
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{advise, rule, StreamFacts};
    use fluidcraft_case::setup::{material, templates::wind_tunnel, EquationOfState, SetupEdit};

    fn setup(speed: f64, gas: bool) -> Setup {
        let mut s = wind_tunnel("part.stl".into(), 1.0, speed, material("Air").unwrap());
        if gas {
            s.physics.0[0].equation_of_state = EquationOfState::air();
            s.physics.0[0].energy = Some(Energy::at(288.15));
        }
        s
    }

    /// What the API gives for a pressure-based case: the stream of the finite-volume solver (no
    /// Mach number of its own) and the gas.
    fn facts(s: &Setup, speed: f64) -> Facts {
        let stream = StreamFacts {
            physics: "Fluid".into(),
            fluid: "Air".into(),
            speed,
            density: 1.225,
            mach: None,
            reflecting_sides: vec![],
            free_stream: None,
            constant_viscosity: None,
            laminar_flux: None,
        };
        Facts { solver: SolverKind::Fv, stream: Some(stream), gas: GasFacts::of(s), ..Default::default() }
    }

    fn mach_rules(f: &Facts) -> Vec<Issue> {
        let v: Vec<Issue> = advise(f).into_iter().filter(|i| i.rule.starts_with("bp.physics.compressibility") || i.rule.starts_with("bp.physics.shock_waves")).collect();
        assert!(v.iter().all(|i| rule(&i.rule).is_some()), "{v:?}");
        v
    }

    #[test]
    fn the_gas_takes_its_mach_number_from_its_own_speed_of_sound() {
        // 340.3 m/s is the speed of sound of air at 15 °C: Mach 1; hotter gas is faster, so the same inlet speed is slower
        let mut s = setup(340.3, true);
        let g = GasFacts::of(&s).expect("an ideal gas");
        assert_eq!((g.physics.as_str(), g.temperature), ("Fluid", 288.15));
        assert!((g.mach.unwrap() - 1.0).abs() < 1e-3, "{g:?}");
        s.physics.0[0].energy = Some(Energy::at(600.0));
        let hot = GasFacts::of(&s).unwrap().mach.unwrap();
        assert!((hot - (288.15f64 / 600.0).sqrt()).abs() < 2e-3, "{hot}");
        // a constant density has no gas; no inlet speed has no Mach number
        assert!(GasFacts::of(&setup(100.0, false)).is_none());
        assert!(GasFacts::of(&setup(0.0, true)).unwrap().mach.is_none());
    }

    #[test]
    fn the_gas_is_silent_below_mach_0_7_and_warns_with_the_way_to_shock_capturing_from_it() {
        for speed in [30.0, 150.0, 0.69 * 340.3] {
            let s = setup(speed, true);
            assert!(mach_rules(&facts(&s, speed)).is_empty(), "{speed} m/s: {:?}", mach_rules(&facts(&s, speed)));
        }
        let speed = 0.75 * 340.3;
        let v = mach_rules(&facts(&setup(speed, true), speed));
        assert_eq!(v.len(), 1, "{v:?}");
        let i = &v[0];
        assert_eq!(i.rule, "bp.physics.shock_waves");
        assert_eq!(i.node.to_string(), "physics/Fluid");
        assert!(i.message.contains("Mach 0.75") && i.message.contains("does not capture them") && i.message.contains("up to about Mach 0.8"), "{}", i.message);
        assert!(i.hint.as_deref().unwrap().contains("density based"), "{i:?}");
        let fix = i.fix.as_ref().unwrap();
        assert_eq!((fix.command.as_str(), &fix.params), ("solver.set", &json!({"method": {"method": "fv_density", "flux": "hllc"}})));
        // the lattice Boltzmann solver and the density-based solver have rules of their own
        let f = Facts { solver: SolverKind::Lbm, ..facts(&setup(speed, true), speed) };
        assert!(advise(&f).iter().all(|i| !i.message.contains("pressure-based solver does not capture")), "{:?}", advise(&f));
    }

    #[test]
    fn a_constant_density_in_the_compressible_band_is_offered_the_gas_and_the_fix_sets_it() {
        // Mach 0.44 with a constant density: the old warning, and now a fix that makes the air an ideal gas
        let mut s = setup(150.0, false);
        let v = mach_rules(&facts(&s, 150.0));
        assert_eq!(v.len(), 1, "{v:?}");
        assert_eq!(v[0].rule, "bp.physics.compressibility");
        assert!(v[0].hint.as_deref().unwrap().contains("first look") && v[0].hint.as_deref().unwrap().contains("ideal gas"), "{:?}", v[0].hint);
        let fix = v[0].fix.clone().expect("the gas as a fix");
        assert_eq!(fix.command, "physics.set");
        let mut p = fix.params.clone();
        p["command"] = json!(fix.command);
        s.apply(serde_json::from_value::<SetupEdit>(p).unwrap()).unwrap();
        assert!(!s.physics.0[0].equation_of_state.is_constant_density());
        assert!(s.physics.0[0].energy.is_some(), "the gas brings the energy equation");
        // with the gas on, the same speed is nothing to warn of
        assert!(mach_rules(&facts(&s, 150.0)).is_empty());
        // the lattice has no gas to offer
        let lbm = Facts { solver: SolverKind::Lbm, ..facts(&setup(150.0, false), 150.0) };
        assert!(mach_rules(&lbm).iter().all(|i| i.fix.is_none()), "{:?}", mach_rules(&lbm));
    }
}
