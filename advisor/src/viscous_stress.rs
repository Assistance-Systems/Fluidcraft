// SPDX-License-Identifier: AGPL-3.0-or-later
//! Advice for the full viscous stress at the free surface, from the setup alone:
//!
//! * `bp.vof_viscous_damping.wave`: waves on a free surface whose wave Reynolds number
//!   Re_w = ω / (ν k²) (ω the angular frequency of the wave, k its wavenumber, ν the kinematic
//!   viscosity of the liquid) is 1000 or less, with the full viscous stress at the interface
//!   off. A small gravity wave on a liquid loses its amplitude at the rate 2 ν k² (Lamb 1932,
//!   arts. 348–349; Landau & Lifshitz, *Fluid Mechanics*, §25), so Re_w = 1000 is a loss of
//!   4π / Re_w = 1.3 % of the amplitude in each period. Below it the damping shows in the wave's
//!   height within a few periods, and the momentum equation's Laplacian alone gives the wave
//!   about half of it (`fluidcraft_case::viscous_stress`).
//!
//! Water at the scale of ships and sea (a period of a second or more) has Re_w of 10⁵ and more,
//! and the rule says nothing; oils, glycerol and melts, and ripples a few centimetres long, do
//! not.

use crate::{Facts, SolverKind};
use fluidcraft_case::setup::{Phases, Setup};
use fluidcraft_case::units::In;
use fluidcraft_case::{Issue, NodePath};
use fluidcraft_waves::WaveSpec;
use serde::{Deserialize, Serialize};
use serde_json::json;
use std::f64::consts::PI;

/// The wave Reynolds number ω / (ν k²) at or below which the rule speaks: a loss of 4π / 1000 =
/// 1.3 % of the amplitude in each period (the rate of the loss is 2 ν k², Lamb 1932 art. 349).
pub const REYNOLDS_LIMIT: f64 = 1000.0;

/// The waves of the free-surface physics of the first region and the liquid they run on.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct ViscousStressFacts {
    /// The physics (tree node `physics/<name>`).
    pub physics: String,
    /// The liquid's name.
    pub liquid: String,
    /// The full viscous stress is on.
    pub on: bool,
    /// The liquid's kinematic viscosity, m²/s.
    pub nu: f64,
    /// The period of the waves (the peak period of a sea), s.
    pub period: f64,
    /// The wavelength of the linear wave of that period in the water's depth, m.
    pub wavelength: f64,
    /// ω / (ν k²) of that wave.
    pub reynolds: f64,
}

impl ViscousStressFacts {
    /// The facts of `setup`'s first region; None without a free surface, waves, or a liquid with a viscosity.
    pub fn of(setup: &Setup) -> Option<ViscousStressFacts> {
        let region = setup.regions.get(0)?;
        let p = setup.physics.by_name(&region.physics)?;
        let Phases::FreeSurface { liquid, .. } = &p.phases else { return None };
        let w = p.waves.as_ref()?;
        let m = setup.material(liquid)?;
        if !(m.density > 0.0 && m.viscosity > 0.0) {
            return None;
        }
        let nu = m.viscosity / m.density;
        let period = match &w.wave {
            WaveSpec::Regular { period, .. } => *period,
            WaveSpec::Irregular(i) => 2.0 * PI / i.spectrum.peak(),
        };
        if !(period.is_finite() && period > 0.0) {
            return None;
        }
        let g = p.gravity.map(|g| (g[0] * g[0] + g[1] * g[1] + g[2] * g[2]).sqrt()).filter(|g| *g > 0.0).unwrap_or(9.80665);
        let depth = w.depth.or(region.sea_mesh.as_ref().map(|m| m.domain_depth.value)).filter(|d| *d > 0.0).unwrap_or(1e6);
        let omega = 2.0 * PI / period;
        let k = fluidcraft_waves::linear_wave_number(omega, depth, 0.0, g);
        (k.is_finite() && k > 0.0).then(|| ViscousStressFacts {
            physics: p.name.clone(),
            liquid: liquid.clone(),
            on: p.full_viscous_stress,
            nu,
            period,
            wavelength: 2.0 * PI / k,
            reynolds: omega / (nu * k * k),
        })
    }
}

pub(crate) fn rules(f: &Facts, v: &mut Vec<Issue>) {
    let Some(x) = &f.viscous_stress else { return };
    if f.solver != SolverKind::Fv || x.on || x.reynolds.is_nan() || x.reynolds > REYNOLDS_LIMIT {
        return;
    }
    let loss = 100.0 * (1.0 - (-4.0 * PI / x.reynolds).exp());
    v.push(
        Issue::info(
            NodePath::new(&["physics", &x.physics]),
            format!(
                "the waves (period {:.3} s, wavelength {:.3}) on {} (kinematic viscosity {:.2e} m²/s) have a wave Reynolds number ω/(ν k²) of {:.0}: viscous damping takes {:.1} % of their amplitude in each period. The momentum equation takes the viscous force at the interface as the Laplacian of the velocity alone, which gives the waves about half of that damping; the full viscous stress at the interface adds the rest (it runs on the CPU)",
                x.period, In(x.wavelength, "m"), x.liquid, x.nu, x.reynolds, loss
            ),
        )
        .rule("bp.vof_viscous_damping.wave")
        .fix("Switch the full viscous stress on", "full_viscous_stress.set", json!({"physics": x.physics, "on": true})),
    );
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{advise, rule};
    use fluidcraft_case::setup::{material, templates::wind_tunnel, SetupEdit, Time, Waves};

    fn setup(period: f64) -> Setup {
        let mut s = wind_tunnel("part.stl".into(), 1.0, 2.0, material("Air").unwrap());
        let c = &mut s.physics.0[0];
        c.phases = Phases::FreeSurface { liquid: "Water".into(), gas: "Air".into(), compressible_gas: false };
        c.time = Time::Transient;
        c.gravity = Some(fluidcraft_case::setup::STANDARD_GRAVITY);
        c.waves = Some(Waves::regular(0.01, period));
        s
    }

    fn facts(s: &Setup) -> Facts {
        Facts { solver: SolverKind::Fv, viscous_stress: ViscousStressFacts::of(s), ..Default::default() }
    }

    fn mine(f: &Facts) -> Option<Issue> {
        let v: Vec<Issue> = advise(f).into_iter().filter(|i| i.rule == "bp.vof_viscous_damping.wave").collect();
        assert!(v.len() <= 1 && v.iter().all(|i| rule(&i.rule).is_some()), "{v:?}");
        v.into_iter().next()
    }

    #[test]
    fn the_wave_reynolds_number_is_that_of_the_linear_wave() {
        // deep water, 0.1 s: ω = 62.83, k = ω²/g = 402.5, ν = 1.0e-6 (water at 20 °C) ⇒ Re = ω/(ν k²) = 388
        let x = ViscousStressFacts::of(&setup(0.1)).unwrap();
        let (omega, k) = (2.0 * PI / 0.1, (2.0 * PI / 0.1_f64).powi(2) / 9.80665);
        assert!((x.reynolds / (omega / (x.nu * k * k)) - 1.0).abs() < 1e-6, "{x:?}");
        assert!((x.wavelength * k / (2.0 * PI) - 1.0).abs() < 1e-6, "{x:?}");
        assert!(x.reynolds > 200.0 && x.reynolds < 600.0, "{x:?}");
        // a ship-scale swell is well beyond the limit
        assert!(ViscousStressFacts::of(&setup(8.0)).unwrap().reynolds > 1e6);
        // no waves, no free surface: no facts
        let mut s = setup(0.1);
        s.physics.0[0].waves = None;
        assert!(ViscousStressFacts::of(&s).is_none());
    }

    #[test]
    fn short_waves_on_a_viscous_liquid_get_the_advice_and_its_fix_switches_the_stress_on() {
        let mut s = setup(0.1);
        let i = mine(&facts(&s)).expect("advice for 0.1 s waves on water");
        assert_eq!(i.node.to_string(), "physics/Fluid");
        assert!(i.message.contains("wave Reynolds number"), "{}", i.message);
        let fix = i.fix.unwrap();
        assert_eq!(fix.command, "full_viscous_stress.set");
        let mut p = fix.params.clone();
        p["command"] = json!(fix.command);
        s.apply(serde_json::from_value::<SetupEdit>(p).unwrap()).unwrap();
        assert!(s.physics.0[0].full_viscous_stress);
        assert!(mine(&facts(&s)).is_none(), "on: nothing to say");
        // waves of a ship's scale: nothing to say
        assert!(mine(&facts(&setup(5.0))).is_none());
        // the lattice Boltzmann solver has no free surface of this kind
        let f = Facts { solver: SolverKind::Lbm, ..facts(&setup(0.1)) };
        assert!(mine(&f).is_none());
    }
}
